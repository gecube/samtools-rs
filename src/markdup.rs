//! samtools markdup (bam_markdup.c). The read buffer keeps klist's node pool (freed nodes reused last-in first-out),
//! so a duplicate chain that points at a read already written behaves as the C code's pointers do.
//!
//! samtools holds every record from the one being read back to the first that may still be marked, however many start
//! at one position. SAMTOOLS_RS_MARKDUP_MEM=SIZE (this port only) bounds the bytes of those records: past it the oldest
//! wait in a temporary file (Spill) and come back, in the same order, to be written.

use std::collections::HashMap;
use std::io::Write;

use crate::alnout::{AlnOut, OutOpts, global_longs, parse_out_fmt};
use crate::bam::{Header, Record, aux2i, skip_aux};
use crate::getopt::{HasArg::*, getopt_long, lo};
use crate::posixre::Re;
use crate::samin::AlnIn;
use crate::tmpfile::TmpFile;

const O_FF: i8 = 2;
const O_RR: i8 = 3;
const O_FR: i8 = 5;
const O_RF: i8 = 7;
const R_LE: i8 = 11;
const R_RI: i8 = 13;
const BMD_WARNING_MAX: i64 = 10;
const MD_MIN_QUALITY: u8 = 15;

const FPAIRED: u16 = 1;
const FUNMAP: u16 = 4;
const FMUNMAP: u16 = 8;
const FREVERSE: u16 = 16;
const FMREVERSE: u16 = 32;
const FREAD1: u16 = 64;
const FSECONDARY: u16 = 256;
const FQCFAIL: u16 = 512;
const FDUP: u16 = 1024;
const FSUPP: u16 = 2048;

#[derive(Clone, Copy, Default, PartialEq, Eq, Hash, Debug)]
struct Key {
    this_coord: i64,
    other_coord: i64,
    this_ref: i32,
    other_ref: i32,
    barcode: i32,
    read_group: i32,
    single: i8,
    leftmost: i8,
    orientation: i8,
}

/// key_equal's notion of a key: other_* and leftmost only count for pairs.
#[derive(PartialEq, Eq, Hash)]
struct HKey(i64, i8, i32, i8, i32, i32, i64, i8, i32);

/// The read hashes' hasher (FxHash's multiply-rotate): the maps are never iterated, so the hash function decides
/// nothing but speed, and SipHash was a tenth of markdup's time.
#[derive(Default, Clone, Copy)]
struct KeyHasher(u64);

impl KeyHasher {
    #[inline]
    fn add(&mut self, v: u64) {
        self.0 = (self.0.rotate_left(5) ^ v).wrapping_mul(0x517c_c1b7_2722_0a95);
    }
}

impl std::hash::Hasher for KeyHasher {
    fn write(&mut self, bytes: &[u8]) {
        for c in bytes.chunks(8) {
            let mut b = [0u8; 8];
            b[..c.len()].copy_from_slice(c);
            self.add(u64::from_le_bytes(b));
        }
    }
    #[inline]
    fn write_u8(&mut self, v: u8) {
        self.add(v as u64);
    }
    #[inline]
    fn write_u32(&mut self, v: u32) {
        self.add(v as u64);
    }
    #[inline]
    fn write_u64(&mut self, v: u64) {
        self.add(v);
    }
    #[inline]
    fn write_i8(&mut self, v: i8) {
        self.add(v as u8 as u64);
    }
    #[inline]
    fn write_i32(&mut self, v: i32) {
        self.add(v as u32 as u64);
    }
    #[inline]
    fn write_i64(&mut self, v: i64) {
        self.add(v as u64);
    }
    #[inline]
    fn write_usize(&mut self, v: usize) {
        self.add(v as u64);
    }
    fn finish(&self) -> u64 {
        self.0
    }
}

type KeyMap<V> = HashMap<HKey, V, std::hash::BuildHasherDefault<KeyHasher>>;

fn hkey(k: &Key) -> HKey {
    if k.single != 0 {
        HKey(k.this_coord, k.orientation, k.this_ref, k.single, k.barcode, k.read_group, 0, 0, 0)
    } else {
        HKey(k.this_coord, k.orientation, k.this_ref, k.single, k.barcode, k.read_group, k.other_coord, k.leftmost, k.other_ref)
    }
}

/// A node's number, or none, in 4 bytes: at a deep position millions of nodes wait.
#[derive(Clone, Copy)]
struct Link(u32);

impl Link {
    const NONE: Link = Link(u32::MAX);
    fn to(n: usize) -> Link {
        Link(n as u32)
    }
    fn get(self) -> Option<usize> {
        (self.0 != u32::MAX).then_some(self.0 as usize)
    }
}

impl Default for Link {
    fn default() -> Link {
        Link::NONE
    }
}

/// A link of a chain of duplicates, or none: the node's number, whether the link was taken over from one whose read had
/// gone already, and the node's `turn` when it was made. One bit is enough for that: the list is first in, first out, so
/// a node that changes its read after the link was made keeps the new one longer than the link's own read stays.
#[derive(Clone, Copy)]
struct Chained(u32);

impl Chained {
    const NONE: Chained = Chained(u32::MAX);
    fn is_some(self) -> bool {
        self.0 != u32::MAX
    }
    fn node(self) -> usize {
        self.0 as usize >> 2
    }
}

impl Default for Chained {
    fn default() -> Chained {
        Chained::NONE
    }
}

/// A node's record. Of one put aside in a file (Spill) only what may still be asked for is here, or nothing.
struct Held(Option<Box<Record>>);

impl Default for Held {
    fn default() -> Held {
        Held(Some(Box::default()))
    }
}

impl std::ops::Deref for Held {
    type Target = Record;
    #[inline]
    fn deref(&self) -> &Record {
        self.0.as_deref().expect("a record nobody asks for")
    }
}

impl std::ops::DerefMut for Held {
    #[inline]
    fn deref_mut(&mut self) -> &mut Record {
        self.0.get_or_insert_default()
    }
}

#[derive(Default)]
struct Entry {
    /// The pair's key; the read's own when it has no mate. Every read has this_ref.
    key: Key,
    /// With `key` and `pos`, the key of the read by itself.
    own_orientation: i8,
    /// The entries of the hashes that go when the read does: those its keys made.
    in_pair_hash: bool,
    in_single_hash: bool,
    dup_checked: bool,
    /// The read has been written and the node not given to another yet.
    gone: bool,
    /// Flips each time the node is given to a read: a link (Chained) then knows whether it is still the same one.
    turn: bool,
    b: Held,
    duplicate: Chained,
    original: Chained,
    /// The next node of the list, or of the free ones.
    next: Link,
    dc: i32,
    pos: i64,
    read_group: u32,
    /// The record is in the file, and its score here.
    aside: bool,
    /// Its bytes as Spill counts them.
    size: u32,
    score: i64,
}

impl Entry {
    fn own_key(&self) -> Key {
        Key { single: 1, this_coord: self.pos, orientation: self.own_orientation, other_coord: 0, other_ref: 0, leftmost: 0, ..self.key }
    }
}

/// klist with kmempool: node indices, freed nodes reused LIFO; a node's data stays as it was until reused.
///
/// With a -l smaller than a read's soft clip a read may come after others at its place have been written. The links of
/// its chain then lead to nodes that are free, or have another read by now. samtools follows them all the same, and so
/// does this, until one leads it to a record it has freed, to an endless loop or past the end of a list: there it crashes
/// or hangs (samtools#2468). From then on (`lost`) only links whose read is still waiting are followed here.
struct KList {
    nodes: Vec<Entry>,
    free: Link,
    head: usize,
    tail: usize,
    lost: bool,
}

impl KList {
    fn new() -> KList {
        let mut k = KList { nodes: Vec::new(), free: Link::NONE, head: 0, tail: 0, lost: false };
        let h = k.alloc();
        k.head = h;
        k.tail = h;
        k
    }
    fn alloc(&mut self) -> usize {
        match self.free.get() {
            Some(i) => {
                self.free = self.nodes[i].next;
                i
            }
            None => {
                assert!(self.nodes.len() < Chained::NONE.node());
                self.nodes.push(Entry::default());
                self.nodes.len() - 1
            }
        }
    }
    /// kl_pushp: the old tail's slot, a new sentinel behind it.
    fn pushp(&mut self) -> usize {
        let p = self.alloc();
        self.nodes[p].next = Link::NONE;
        let q = self.tail;
        self.nodes[q].next = Link::to(p);
        self.nodes[q].gone = false;
        self.nodes[q].turn = !self.nodes[q].turn;
        self.tail = p;
        q
    }
    fn shift(&mut self) {
        let p = self.head;
        let Some(n) = self.nodes[p].next.get() else { return };
        self.head = n;
        self.nodes[p].next = self.free;
        self.nodes[p].gone = true;
        self.free = Link::to(p);
    }
    fn link(&self, n: usize, stale: bool) -> Chained {
        Chained((n as u32) << 2 | (stale as u32) << 1 | self.nodes[n].turn as u32)
    }
    /// Whether the read that `l` was made for has given its node to another.
    fn stale(&self, l: Chained) -> bool {
        l.0 & 3 != self.nodes[l.node()].turn as u32
    }
    fn follow(&self, l: Chained) -> Option<usize> {
        (l.is_some() && !(self.lost && self.stale(l))).then(|| l.node())
    }
    fn duplicate(&self, n: usize) -> Option<usize> {
        self.follow(self.nodes[n].duplicate)
    }
    fn set_duplicate(&mut self, n: usize, to: usize) {
        self.nodes[n].duplicate = self.link(to, false);
    }
    fn set_original(&mut self, n: usize, to: usize) {
        self.nodes[n].original = self.link(to, false);
    }
    /// The duplicates of `from` are those of `n` too.
    fn share_duplicates(&mut self, n: usize, from: usize) {
        let l = self.nodes[from].duplicate;
        if let Some(d) = self.follow(l) {
            self.nodes[n].duplicate = self.link(d, self.stale(l));
        }
    }
    /// `n` after the last of the duplicates of `of`.
    fn append(&mut self, of: usize, n: usize) {
        let (mut last, mut round, mut stale) = (of, Round::new(of), false);
        while let Some(d) = self.duplicate(last) {
            if round.again(d) {
                self.lost = true;
                return;
            }
            stale |= self.stale(self.nodes[last].duplicate);
            last = d;
        }
        self.nodes[last].duplicate = self.link(n, stale);
    }
    /// Whether the node has no read: it has been written, or it is the slot the next one would have gone to.
    fn empty(&self, n: usize) -> bool {
        let e = &self.nodes[n];
        e.gone || e.b.0.as_ref().is_some_and(|b| b.data.is_empty())
    }
}

/// Notices that a walk along a chain goes round (Brent's algorithm: a node is compared with one passed before, moved
/// up each time the steps double).
struct Round {
    mark: usize,
    steps: usize,
    next: usize,
}

impl Round {
    fn new(start: usize) -> Round {
        Round { mark: start, steps: 0, next: 1 }
    }
    /// Whether `n`, the next node of the walk, has been passed.
    #[inline]
    fn again(&mut self, n: usize) -> bool {
        if n == self.mark {
            return true;
        }
        self.steps += 1;
        if self.steps == self.next {
            *self = Round { mark: n, steps: 0, next: 2 * self.next };
        }
        false
    }
}

#[derive(Clone, Copy, Default)]
struct Stats {
    reading: i64,
    writing: i64,
    excluded: i64,
    duplicate: i64,
    single: i64,
    pair: i64,
    single_dup: i64,
    examined: i64,
    optical: i64,
    single_optical: i64,
    np_duplicate: i64,
    np_opt_duplicate: i64,
}

struct DupMap {
    name: Option<Vec<u8>>,
    ty: u8,
    read_group: usize,
}

struct Param {
    remove_dups: bool,
    max_length: i32,
    do_stats: bool,
    supp: bool,
    tag: bool,
    opt_dist: i32,
    no_pg: bool,
    clear: bool,
    mode_seq: bool,
    write_index: bool,
    include_fails: bool,
    check_chain: bool,
    stats_file: Option<String>,
    arg_list: Vec<u8>,
    out_fn: String,
    rgx: Option<Re>,
    rgx_x: usize,
    rgx_y: usize,
    rgx_t: usize,
    barcode: Option<[u8; 2]>,
    bc_rgx: Option<Re>,
    read_groups: bool,
    json: bool,
    dc: bool,
    move_umi: bool,
    umi_sep: u8,
    prefix: String,
    mem: Option<usize>,
}

fn do_hash(key: &[u8]) -> u32 {
    let mut hash: u32 = 0;
    for &k in key {
        hash = hash.wrapping_add(k as u32);
        hash = hash.wrapping_add(hash << 10);
        hash ^= hash >> 6;
    }
    hash = hash.wrapping_add(hash << 3);
    hash ^= hash >> 11;
    hash = hash.wrapping_add(hash << 15);
    hash
}

fn calc_score(b: &Record) -> i64 {
    let qo = b.qual_off();
    let mut s = 0i64;
    for i in 0..b.l_qseq.max(0) as usize {
        let q = b.data[qo + i];
        if q >= MD_MIN_QUALITY {
            s += q as i64;
        }
    }
    s
}

fn get_mate_score(b: &Record) -> i64 {
    match b.aux_find(*b"ms") {
        Some(s) => aux2i(&b.data, s),
        None => {
            eprintln!("samtools markdup: error, no ms score tag. Please run samtools fixmate on file first.\n");
            -1
        }
    }
}

fn op_chr(c: u32) -> u8 {
    *b"MIDNSHP=XB??????".get((c & 0xf) as usize).unwrap_or(&b'?')
}

fn unclipped_start(b: &Record) -> i64 {
    let mut clipped = 0i64;
    for i in 0..b.n_cigar as usize {
        let c = op_chr(b.cigar(i));
        if c == b'S' || c == b'H' {
            clipped += (b.cigar(i) >> 4) as i64;
        } else {
            break;
        }
    }
    b.pos - clipped + 1
}

fn unclipped_end(b: &Record) -> i64 {
    let end = b.endpos();
    let mut clipped = 0i64;
    for i in (0..b.n_cigar as usize).rev() {
        let c = op_chr(b.cigar(i));
        if c == b'S' || c == b'H' {
            clipped += (b.cigar(i) >> 4) as i64;
        } else {
            break;
        }
    }
    end + clipped
}

fn cigar_num(c: &[u8], p: &mut usize) -> i64 {
    if c.get(*p).is_some_and(|x| x.is_ascii_digit()) {
        let (v, n) = crate::getopt::strtol(&c[*p..], 10);
        *p += n;
        v
    } else {
        1
    }
}

fn unclipped_other_start(op: i64, cig: &[u8]) -> i64 {
    let mut p = 0;
    let mut clipped = 0i64;
    while p < cig.len() && cig[p] != b'*' {
        let num = cigar_num(cig, &mut p);
        let c = cig.get(p).copied().unwrap_or(0);
        if c == b'S' || c == b'H' {
            clipped += num;
        } else {
            break;
        }
        p += 1;
    }
    op - clipped + 1
}

fn unclipped_other_end(op: i64, cig: &[u8]) -> i64 {
    let mut p = 0;
    let mut refpos = 0i64;
    let mut skip = true;
    while p < cig.len() && cig[p] != b'*' {
        let num = cigar_num(cig, &mut p);
        match cig.get(p).copied().unwrap_or(0) {
            b'M' | b'D' | b'N' | b'=' | b'X' => {
                refpos += num;
                skip = false;
            }
            b'S' | b'H' => {
                if !skip {
                    refpos += num;
                }
            }
            _ => {}
        }
        p += 1;
    }
    op + refpos
}

fn is_rev(b: &Record) -> bool {
    b.flag & FREVERSE != 0
}
fn is_mrev(b: &Record) -> bool {
    b.flag & FMREVERSE != 0
}

fn barcode_of(param: &Param, b: &Record, warnings: &mut i64) -> i32 {
    let mut barcode = 0i32;
    if let Some(t) = param.barcode {
        if let Some(s) = b.aux_find(t) {
            match b.aux_z(s) {
                None => {
                    *warnings += 1;
                    if *warnings <= BMD_WARNING_MAX {
                        eprintln!("samtools markdup: warning, {} tag wrong type. Aux tag needs to be a string type.\n", String::from_utf8_lossy(&t));
                    }
                }
                Some(v) => barcode = do_hash(v) as i32,
            }
        }
    } else if let Some(re) = &param.bc_rgx {
        let qn = b.qname();
        match re.exec(qn, 2) {
            Some(m) => {
                if m[1].0 != -1 {
                    barcode = do_hash(&qn[m[1].0 as usize..m[1].1 as usize]) as i32;
                } else {
                    *warnings += 1;
                    if *warnings <= BMD_WARNING_MAX {
                        eprintln!("samtools markdup: warning, barcode regex unable to match substring on {}.\n", String::from_utf8_lossy(qn));
                    }
                }
            }
            None => {
                *warnings += 1;
                if *warnings <= BMD_WARNING_MAX {
                    eprintln!("samtools markdup: warning, barcode regex match error \"regexec() failed to match\" on {}.\n", String::from_utf8_lossy(qn));
                }
            }
        }
    }
    barcode
}

fn warn_cap(warnings: i64, incoming: i64, what: &str) {
    if warnings == BMD_WARNING_MAX && incoming != warnings {
        eprintln!("samtools markdup: warning, {warnings} {what} warnings.  New warnings will not be reported.\n");
    }
}

fn make_pair_key(param: &Param, b: &Record, rg: i32, warnings: &mut i64) -> Result<Key, ()> {
    let incoming = *warnings;
    let this_ref = b.tid + 1;
    let other_ref = b.mtid + 1;
    let mut this_coord = unclipped_start(b);
    let this_end = unclipped_end(b);
    let cig: Vec<u8> = match b.aux_find(*b"MC") {
        Some(s) => match b.aux_z(s) {
            Some(v) => v.to_vec(),
            None => {
                eprintln!("samtools markdup: error, MC tag wrong type. Please use the MC tag provided by samtools fixmate.\n");
                return Err(());
            }
        },
        None => {
            eprintln!("samtools markdup: error, no MC tag. Please run samtools fixmate on file first.\n");
            return Err(());
        }
    };
    let other_end = unclipped_other_end(b.mpos, &cig);
    let mut other_coord = unclipped_other_start(b.mpos, &cig);
    let orientation: i8;
    let leftmost: bool;
    let (rev, mrev) = (is_rev(b), is_mrev(b));
    if !param.mode_seq {
        leftmost = if this_ref != other_ref {
            this_ref < other_ref
        } else if rev == mrev {
            if !rev { this_coord <= other_coord } else { this_end <= other_end }
        } else if rev {
            this_end <= other_coord
        } else {
            this_coord <= other_end
        };
        if leftmost {
            if rev == mrev {
                other_coord = other_end;
                orientation = if !rev {
                    if b.flag & FREAD1 != 0 { O_FF } else { O_RR }
                } else if b.flag & FREAD1 != 0 {
                    O_RR
                } else {
                    O_FF
                };
            } else if !rev {
                orientation = O_FR;
                other_coord = other_end;
            } else {
                orientation = O_RF;
                this_coord = this_end;
            }
        } else if rev == mrev {
            this_coord = this_end;
            orientation = if !rev {
                if b.flag & FREAD1 != 0 { O_RR } else { O_FF }
            } else if b.flag & FREAD1 != 0 {
                O_FF
            } else {
                O_RR
            };
        } else if !rev {
            orientation = O_RF;
            other_coord = other_end;
        } else {
            orientation = O_FR;
            this_coord = this_end;
        }
    } else {
        let l: i64 = if this_ref != other_ref {
            (this_ref - other_ref) as i64
        } else if rev == mrev {
            if !rev { this_coord - other_coord } else { this_end - other_end }
        } else if rev {
            this_end - other_coord
        } else {
            this_coord - other_end
        };
        leftmost = if l < 0 {
            true
        } else if l > 0 {
            false
        } else if b.pos == b.mpos {
            b.flag & FREAD1 != 0
        } else {
            b.pos < b.mpos
        };
        orientation = if leftmost {
            if rev == mrev {
                if !rev { O_FF } else { O_RR }
            } else if !rev {
                O_FR
            } else {
                O_RF
            }
        } else if rev == mrev {
            if !rev { O_RR } else { O_FF }
        } else if !rev {
            O_RF
        } else {
            O_FR
        };
        this_coord = if !rev { unclipped_start(b) } else { unclipped_end(b) };
        other_coord = if !mrev { unclipped_other_start(b.mpos, &cig) } else { unclipped_other_end(b.mpos, &cig) };
    }
    let barcode = barcode_of(param, b, warnings);
    warn_cap(*warnings, incoming, "barcode read");
    Ok(Key {
        single: 0,
        this_ref,
        this_coord,
        other_ref,
        other_coord,
        leftmost: if leftmost { R_LE } else { R_RI },
        orientation,
        barcode,
        read_group: rg,
    })
}

fn make_single_key(param: &Param, b: &Record, rg: i32, warnings: &mut i64) -> Key {
    let incoming = *warnings;
    let (this_coord, orientation) = if is_rev(b) { (unclipped_end(b), O_RR) } else { (unclipped_start(b), O_FF) };
    let barcode = barcode_of(param, b, warnings);
    warn_cap(*warnings, incoming, "barcode read");
    Key { single: 1, this_ref: b.tid + 1, this_coord, orientation, barcode, read_group: rg, ..Default::default() }
}

fn has_mate(b: &Record) -> bool {
    b.flag & FPAIRED != 0 && b.flag & FMUNMAP == 0 && !(b.mtid == -1 && b.mpos == -1)
}

/// get_coordinates: Some((t_beg, t_end, x, y)); Err(true) a coordinate warning (counts), Err(false) a regex miss.
fn get_coordinates(param: &Param, name: &[u8], warnings: &mut i64) -> Result<(usize, usize, i64, i64), i32> {
    let warn = |w: &mut i64, msg: String| {
        *w += 1;
        if *w <= BMD_WARNING_MAX {
            eprintln!("samtools markdup: {msg}");
        }
    };
    let ns = String::from_utf8_lossy(name).into_owned();
    match &param.rgx {
        None => {
            let (mut sep, mut xpos, mut ypos) = (0, 0usize, 0usize);
            for (pos, &c) in name.iter().enumerate() {
                if c == b':' {
                    sep += 1;
                    match sep {
                        2 => xpos = pos + 1,
                        3 => ypos = pos + 1,
                        4 => {
                            xpos = ypos;
                            ypos = pos + 1;
                        }
                        5 => xpos = pos + 1,
                        6 => ypos = pos + 1,
                        _ => {}
                    }
                }
            }
            if !(sep == 3 || sep == 4 || sep == 6 || sep == 7) {
                warn(warnings, format!("warning, cannot decipher read name {ns} for optical duplicate marking.\n"));
                return Err(1);
            }
            let (x, n) = crate::getopt::strtol(&name[xpos..], 10);
            if n == 0 {
                warn(warnings, format!("warning, cannot decipher x coordinate in {ns} .\n"));
                return Err(1);
            }
            let (y, n) = crate::getopt::strtol(&name[ypos..], 10);
            if n == 0 {
                warn(warnings, format!("warning, cannot decipher y coordinate in {ns} .\n"));
                return Err(1);
            }
            Ok((0, xpos, x, y))
        }
        Some(re) => {
            let nm = if param.rgx_t != 0 { 5 } else { 4 };
            let Some(m) = re.exec(name, nm) else { return Err(-1) };
            let (xpos, xend) = m[param.rgx_x];
            let (ypos, yend) = m[param.rgx_y];
            let (tb, te) = if param.rgx_t != 0 { m[param.rgx_t] } else { (0, 0) };
            if xpos == -1 || ypos == -1 || tb == -1 {
                return Err(-1);
            }
            let xlen = xend - xpos;
            if xlen > 254 {
                warn(warnings, format!("warning, x coordinate string longer than allowed qname length in {ns} ({xlen} long).\n"));
                return Err(1);
            }
            let xs = &name[xpos as usize..xend as usize];
            let (x, n) = crate::getopt::strtol(xs, 10);
            if n == 0 {
                warn(warnings, format!("warning, cannot decipher x coordinate in {ns} ({}).\n", String::from_utf8_lossy(xs)));
                return Err(1);
            }
            let ylen = yend - ypos;
            if ylen > 254 {
                warn(warnings, format!("warning, y coordinate string longer than allowed qname length in {ns} ({ylen} long).\n"));
                return Err(1);
            }
            let ys = &name[ypos as usize..yend as usize];
            let (y, n) = crate::getopt::strtol(ys, 10);
            if n == 0 {
                warn(warnings, format!("warning, cannot decipher y coordinate in {ns} ({}).\n", String::from_utf8_lossy(ys)));
                return Err(1);
            }
            Ok((tb as usize, te as usize, x, y))
        }
    }
}

fn is_optical_duplicate(param: &Param, ori: &Record, dup: &Record, max_dist: i64, warnings: &mut i64) -> bool {
    let o = ori.qname();
    let d = dup.qname();
    let Ok((ob, oe, ox, oy)) = get_coordinates(param, o, warnings) else { return false };
    let Ok((db, de, dx, dy)) = get_coordinates(param, d, warnings) else { return false };
    let (ol, dl) = (oe as i64 - ob as i64, de as i64 - db as i64);
    if ol == dl && o.get(ob..oe) == d.get(db..de) && (ox - dx).abs() <= max_dist && (oy - dy).abs() <= max_dist {
        return true;
    }
    false
}

#[derive(Clone, Default)]
struct Check {
    node: usize,
    score: i64,
    mate_score: i64,
    x: i64,
    y: i64,
    opt: bool,
    beg: usize,
    end: usize,
    len: i32,
}

/// The records put aside (SAMTOOLS_RS_MARKDUP_MEM): always the oldest of the list, which are also the first to be
/// written, so that the file is read in the order it is written.
struct Spill {
    limit: usize,
    /// The bytes of the records in memory, each counted as sort's bam_mem counts it: 80 and its data.
    held: usize,
    /// The oldest node not put aside or passed over yet.
    next: usize,
    file: Option<TmpFile>,
    /// Where a record is read back to; while it is written, what its node held.
    back: Held,
}

/// SAMTOOLS_RS_MARKDUP_MEM's value: a number of bytes, or of K, M or G.
fn mem_size(v: &std::ffi::OsStr) -> Option<usize> {
    let v = v.to_str()?;
    let digits = v.trim_end_matches(|c: char| !c.is_ascii_digit());
    let shift = match &v[digits.len()..] {
        "" => 0,
        "k" | "K" => 10,
        "m" | "M" => 20,
        "g" | "G" => 30,
        _ => return None,
    };
    if !digits.bytes().all(|c| c.is_ascii_digit()) {
        return None;
    }
    digits.parse::<usize>().ok()?.checked_mul(1 << shift).filter(|&n| n > 0)
}

/// What may still be asked for of a record put aside: its fields, its name, its tags ms, do and dt, and whether SA and
/// XA are there. None for a record whose tags do not parse to the end: it stays in memory.
fn kept_part(b: &Record) -> Option<Record> {
    let (d, end) = (&b.data, b.data.len());
    let mut data = Vec::with_capacity(b.l_qname as usize + 8);
    data.extend_from_slice(&d[..b.l_qname as usize]);
    let mut s = b.aux_off();
    while s < end {
        if end - s < 4 {
            return None;
        }
        let next = skip_aux(d, s + 2, end)?;
        if matches!(d[s + 2], b'Z' | b'H') && d[next - 1] != 0 {
            return None;
        }
        match &d[s..s + 2] {
            b"ms" | b"do" | b"dt" => data.extend_from_slice(&d[s..next]),
            b"SA" | b"XA" => data.extend_from_slice(&[d[s], d[s + 1], b'A', b'1']),
            _ => {}
        }
        s = next;
    }
    Some(Record { n_cigar: 0, l_qseq: 0, data, ..*b })
}

struct State<'a> {
    p: &'a Param,
    kl: std::mem::ManuallyDrop<KList>,
    pair_hash: KeyMap<usize>,
    single_hash: KeyMap<usize>,
    dup_hash: HashMap<Vec<u8>, DupMap>,
    stats: Vec<Stats>,
    warn_bc: i64,
    warn_opt: i64,
}

impl State<'_> {
    fn score(&self, node: usize) -> i64 {
        let e = &self.kl.nodes[node];
        if e.aside { e.score } else { calc_score(&e.b) }
    }

    /// The oldest records go to the file until half of the limit is left in memory. `until`, the node to read into
    /// next, does not.
    fn put_aside(&mut self, sp: &mut Spill, until: usize) -> Result<(), ()> {
        while sp.held > sp.limit / 2 && sp.next != until {
            let n = sp.next;
            let e = &self.kl.nodes[n];
            sp.next = e.next.get().unwrap();
            // Without chains a read is asked for again only when a later one meets it in a hash.
            let asked = self.p.check_chain
                || self.pair_hash.get(&hkey(&e.key)) == Some(&n)
                || self.single_hash.get(&hkey(&e.own_key())) == Some(&n);
            let kept = if asked { kept_part(&e.b) } else { None };
            if asked && kept.is_none() {
                continue;
            }
            if sp.file.is_none() {
                sp.file = Some(open_tmp(self.p)?);
            }
            if let Err(err) = sp.file.as_mut().unwrap().push(&e.b) {
                eprintln!("samtools markdup: error, writing the waiting reads to a temporary file failed: {err}.\n");
                return Err(());
            }
            let e = &mut self.kl.nodes[n];
            e.score = calc_score(&e.b);
            e.b = Held(kept.map(Box::new));
            e.aside = true;
            sp.held -= e.size as usize;
        }
        Ok(())
    }

    /// Before node `n`, the oldest, is written: a record put aside comes back, with the flag and the tags it has been
    /// given since.
    fn take_back(&mut self, spill: &mut Option<Spill>, n: usize) -> Result<(), ()> {
        let e = &mut self.kl.nodes[n];
        let Some(sp) = spill.as_mut().filter(|_| e.aside) else { return Ok(()) };
        let b = &mut sp.back;
        if !matches!(sp.file.as_mut().unwrap().pop(b), Ok(true)) {
            eprintln!("samtools markdup: error, failed to read tmp file.\n");
            return Err(());
        }
        if let Some(kept) = &e.b.0 {
            b.flag = kept.flag;
            // in the order they were added
            let mut tags = [*b"do", *b"dt"].map(|t| (kept.aux_find(t), t));
            tags.sort_unstable();
            for (at, tag) in tags {
                if let Some(v) = at.filter(|&s| kept.data[s] == b'Z').and_then(|s| kept.aux_z(s)) {
                    let _ = b.aux_update_str(tag, v);
                }
            }
        }
        std::mem::swap(&mut e.b, b);
        Ok(())
    }

    /// After node `n`, the oldest, is written.
    fn let_go(&mut self, spill: &mut Option<Spill>, n: usize) {
        let Some(sp) = spill else { return };
        let e = &mut self.kl.nodes[n];
        if e.aside {
            std::mem::swap(&mut e.b, &mut sp.back);
        } else {
            sp.held -= e.size as usize;
        }
        if sp.next == n {
            sp.next = e.next.get().unwrap();
        }
    }

    fn mark_duplicates(&mut self, ori: usize, dup_node: usize, read_group: usize, optical_is_pair: bool) -> Result<(), ()> {
        let p = self.p;
        let mut dup_type = 0u8;
        let incoming = self.warn_opt;
        let ori_name = self.kl.nodes[ori].b.qname().to_vec();
        self.kl.nodes[dup_node].b.flag |= FDUP;
        if p.tag && self.kl.nodes[dup_node].b.aux_update_str(*b"do", &ori_name).is_err() {
            eprintln!("samtools markdup: error, unable to append 'do' tag.\n");
            return Err(());
        }
        if p.opt_dist != 0 {
            let mut w = self.warn_opt;
            let opt = is_optical_duplicate(p, &self.kl.nodes[ori].b, &self.kl.nodes[dup_node].b, p.opt_dist as i64, &mut w);
            self.warn_opt = w;
            if opt {
                let _ = self.kl.nodes[dup_node].b.aux_update_str(*b"dt", b"SQ");
                dup_type = b'O';
                let rg = read_group;
                if optical_is_pair {
                    self.stats[rg].optical += 1;
                } else {
                    self.stats[rg].single_optical += 1;
                }
            } else {
                let _ = self.kl.nodes[dup_node].b.aux_update_str(*b"dt", b"LB");
            }
        }
        warn_cap(self.warn_opt, incoming, "decipher read name");
        if p.supp {
            let d = &self.kl.nodes[dup_node].b;
            if d.aux_find(*b"SA").is_some() || d.flag & FMUNMAP != 0 || d.aux_find(*b"XA").is_some() {
                let name = d.qname().to_vec();
                self.dup_hash.entry(name).or_insert(DupMap { name: if p.tag { Some(ori_name) } else { None }, ty: dup_type, read_group });
            }
        }
        Ok(())
    }

    fn optical_retag(&mut self, node: usize, paired: bool, rg: usize) -> Result<(), ()> {
        let mut ret = Ok(());
        if self.kl.nodes[node].b.aux_update_str(*b"dt", b"SQ").is_err() {
            eprintln!("samtools markdup: error, unable to update 'dt' tag.\n");
            ret = Err(());
        }
        if paired {
            self.stats[rg].optical += 1;
        } else {
            self.stats[rg].single_optical += 1;
        }
        if self.p.supp {
            let b = &self.kl.nodes[node].b;
            if b.aux_find(*b"SA").is_some() || b.flag & FMUNMAP != 0 || b.aux_find(*b"XA").is_some() {
                match self.dup_hash.get_mut(b.qname()) {
                    None => {
                        eprintln!("samtools markdup: error, duplicate name {} not found in hash.\n", String::from_utf8_lossy(b.qname()));
                        ret = Err(());
                    }
                    Some(d) => d.ty = b'O',
                }
            }
        }
        ret
    }

    fn check_chain_against_original(&mut self, ori: usize, list: &mut Vec<Check>, rg: usize) -> i32 {
        let p = self.p;
        let mut ret = 0;
        let ori_name = self.kl.nodes[ori].b.qname().to_vec();
        let mut round = Round::new(ori);
        let mut cur = self.kl.duplicate(ori);
        let (mut t_beg, mut t_end, mut x, mut y) = (0usize, 0usize, 0i64, 0i64);
        let mut coord_fail = 0;
        if p.opt_dist != 0 {
            let mut w = self.warn_opt;
            match get_coordinates(p, &ori_name, &mut w) {
                Ok((a, b, c, d)) => {
                    t_beg = a;
                    t_end = b;
                    x = c;
                    y = d;
                }
                Err(e) => coord_fail = e,
            }
            self.warn_opt = w;
        }
        list.clear();
        while let Some(cn) = cur {
            if cn == ori || round.again(cn) {
                self.kl.lost = true;
                let mut seen = std::collections::HashSet::new();
                let once = list.iter().position(|c| !seen.insert(c.node)).unwrap_or(list.len());
                list.truncate(once);
                break;
            }
            if self.kl.empty(cn) {
                // without -d samtools only looks for its do tag
                self.kl.lost |= p.opt_dist != 0;
                self.kl.nodes[cn].dup_checked = true;
                cur = self.kl.duplicate(cn);
                continue;
            }
            let mut c = Check { node: cn, x: -1, y: -1, len: -1, ..Default::default() };
            self.kl.nodes[cn].dup_checked = true;
            if p.tag
                && let Some(s) = self.kl.nodes[cn].b.aux_find(*b"do")
            {
                match self.kl.nodes[cn].b.aux_z(s).map(|v| v.to_vec()) {
                    Some(old) => {
                        if old != ori_name && self.kl.nodes[cn].b.aux_update_str(*b"do", &ori_name).is_err() {
                            eprintln!("samtools markdup: error, unable to update 'do' tag.\n");
                            ret = -1;
                            break;
                        }
                    }
                    None => {
                        eprintln!("samtools markdup: error, 'do' tag has wrong type for read {}.\n", String::from_utf8_lossy(self.kl.nodes[cn].b.qname()));
                        ret = -1;
                        break;
                    }
                }
            }
            if p.opt_dist != 0 && coord_fail == 0 {
                let current_paired = has_mate(&self.kl.nodes[cn].b);
                if let Some(s) = self.kl.nodes[cn].b.aux_find(*b"dt")
                    && self.kl.nodes[cn].b.aux_z(s) == Some(b"SQ")
                {
                    c.opt = true;
                }
                // optical_duplicate_partial
                let mut is_opt = false;
                let dname = self.kl.nodes[cn].b.qname().to_vec();
                let mut w = self.warn_opt;
                let gc = get_coordinates(p, &dname, &mut w);
                self.warn_opt = w;
                if let Ok((db, de, dx, dy)) = gc {
                    let (ol, dl) = (t_end as i64 - t_beg as i64, de as i64 - db as i64);
                    if ol == dl && ori_name.get(t_beg..t_end) == dname.get(db..de) && (x - dx).abs() <= p.opt_dist as i64 && (y - dy).abs() <= p.opt_dist as i64 {
                        is_opt = true;
                    }
                    c.x = dx;
                    c.y = dy;
                    c.beg = db;
                    c.end = de;
                    c.len = (de as i64 - db as i64) as i32;
                }
                if !c.opt && is_opt {
                    if self.optical_retag(cn, current_paired, rg).is_err() {
                        ret = -1;
                        break;
                    }
                    c.opt = true;
                }
                c.score = self.score(cn);
                if current_paired {
                    c.mate_score = get_mate_score(&self.kl.nodes[cn].b);
                    if c.mate_score == -1 {
                        eprintln!("samtools markdup: error, no ms score tag. Please run samtools fixmate on file first.\n");
                        ret = -1;
                        break;
                    }
                }
            }
            cur = self.kl.duplicate(cn);
            list.push(c);
        }
        if ret == 0 && coord_fail != 0 {
            ret = coord_fail;
        }
        self.kl.nodes[ori].dup_checked = true;
        ret
    }

    fn check_duplicate_chain(&mut self, list: &mut [Check], rg: usize) -> Result<(), ()> {
        let p = self.p;
        {
            let nodes = &self.kl.nodes;
            crate::markdup::libc_qsort(list, &|a: &Check, b: &Check| -> i32 {
                let r = a.len - b.len;
                if r != 0 {
                    return r;
                }
                if a.len > 0 {
                    let an = &nodes[a.node].b.qname()[a.beg..a.beg + a.len as usize];
                    let bn = &nodes[b.node].b.qname()[b.beg..b.beg + a.len as usize];
                    let c = memcmp(an, bn);
                    if c != 0 {
                        return c;
                    }
                }
                (a.x - b.x) as i32
            });
        }
        let len = list.len();
        let mut curr = 0usize;
        while curr < len.wrapping_sub(1) {
            let base = list[curr].clone();
            let base_name = self.kl.nodes[base.node].b.qname().to_vec();
            let mut end_name_match = curr;
            loop {
                end_name_match += 1;
                if end_name_match >= len {
                    break;
                }
                let chk = &list[end_name_match];
                let cn = self.kl.nodes[chk.node].b.qname();
                if base.len != chk.len
                    || (base.len > 0 && base_name.get(base.beg..base.beg + base.len as usize) != cn.get(chk.beg..chk.beg + base.len as usize))
                {
                    break;
                }
            }
            if base.len < 0 {
                curr = end_name_match;
                continue;
            }
            while curr < end_name_match {
                let mut count = curr;
                let current_paired = has_mate(&self.kl.nodes[list[curr].node].b);
                loop {
                    count += 1;
                    if !(count < end_name_match && list[count].x - list[curr].x <= p.opt_dist as i64) {
                        break;
                    }
                    if list[curr].opt && list[count].opt {
                        continue;
                    }
                    let ydiff = (list[curr].y - list[count].y).abs();
                    if ydiff > p.opt_dist as i64 {
                        continue;
                    }
                    let mut chk_dup = false;
                    let chk_paired = has_mate(&self.kl.nodes[list[count].node].b);
                    if current_paired != chk_paired {
                        if !chk_paired {
                            chk_dup = true;
                        }
                    } else {
                        let (cb, kb) = (&self.kl.nodes[list[curr].node].b, &self.kl.nodes[list[count].node].b);
                        let (mut cur_score, mut chk_score);
                        if cb.flag & FQCFAIL != kb.flag & FQCFAIL {
                            if cb.flag & FQCFAIL != 0 {
                                cur_score = 0;
                                chk_score = 1;
                            } else {
                                cur_score = 1;
                                chk_score = 0;
                            }
                        } else {
                            cur_score = list[curr].score;
                            chk_score = list[count].score;
                            if current_paired {
                                chk_score += list[count].mate_score;
                                cur_score += list[curr].mate_score;
                            }
                        }
                        if cur_score == chk_score {
                            if kb.qname() < cb.qname() {
                                chk_score += 1;
                            } else {
                                chk_score -= 1;
                            }
                        }
                        if cur_score > chk_score {
                            chk_dup = true;
                        }
                    }
                    if chk_dup {
                        if !list[count].opt {
                            self.optical_retag(list[count].node, chk_paired, rg)?;
                            list[count].opt = true;
                        }
                    } else if !list[curr].opt {
                        self.optical_retag(list[curr].node, current_paired, rg)?;
                        list[curr].opt = true;
                    }
                }
                curr += 1;
            }
        }
        Ok(())
    }

    fn find_duplicate_chains(&mut self, node: usize, list: &mut Vec<Check>) -> Result<(), ()> {
        let mut n = node;
        let mut round = Round::new(node);
        while self.kl.nodes[n].original.is_some() {
            match self.kl.follow(self.kl.nodes[n].original) {
                Some(o) if !round.again(o) => n = o,
                _ => {
                    self.kl.lost = true;
                    return Ok(());
                }
            }
        }
        if self.kl.empty(n) {
            // The read the others are duplicates of has been written: they stay as they were marked.
            self.kl.lost = true;
            return Ok(());
        }
        let rg = self.kl.nodes[n].read_group as usize;
        let r = self.check_chain_against_original(n, list, rg);
        if r != 0 {
            if r < 0 {
                return Err(());
            }
            return Ok(());
        }
        if self.p.opt_dist != 0 {
            if list.is_empty() {
                self.kl.lost = true;
            } else {
                self.check_duplicate_chain(list, rg)?;
            }
        }
        Ok(())
    }

    fn test_for_duplication(&mut self, node: usize) -> Result<(), ()> {
        let p = self.p;
        let rg = self.kl.nodes[node].read_group as usize;
        if has_mate(&self.kl.nodes[node].b) {
            let mut w = self.warn_bc;
            let pair_key = match make_pair_key(p, &self.kl.nodes[node].b, rg as i32, &mut w) {
                Ok(k) => k,
                Err(()) => {
                    self.warn_bc = w;
                    eprintln!("samtools markdup: error, unable to assign pair hash key.\n");
                    return Err(());
                }
            };
            let single_key = make_single_key(p, &self.kl.nodes[node].b, rg as i32, &mut w);
            self.warn_bc = w;
            self.stats[rg].pair += 1;
            let e = &mut self.kl.nodes[node];
            e.pos = single_key.this_coord;
            e.key = pair_key;
            e.own_orientation = single_key.orientation;
            let sk = hkey(&single_key);
            match self.single_hash.get(&sk).copied() {
                None => {
                    self.single_hash.insert(sk, node);
                    self.kl.nodes[node].in_single_hash = true;
                }
                Some(bp) => {
                    if !has_mate(&self.kl.nodes[bp].b) {
                        let dup = bp;
                        if p.check_chain {
                            self.kl.set_duplicate(node, bp);
                            self.kl.set_original(bp, node);
                        }
                        self.single_hash.insert(hkey(&single_key), node);
                        self.kl.nodes[node].dc += 1;
                        self.mark_duplicates(node, dup, rg, false)?;
                        self.stats[rg].single_dup += 1;
                    }
                }
            }
            let pk = hkey(&pair_key);
            match self.pair_hash.get(&pk).copied() {
                None => {
                    self.pair_hash.insert(pk, node);
                    self.kl.nodes[node].in_pair_hash = true;
                }
                Some(bp) => {
                    let (old_score, new_score);
                    let (ob, nb) = (&self.kl.nodes[bp].b, &self.kl.nodes[node].b);
                    if ob.flag & FQCFAIL != nb.flag & FQCFAIL {
                        if ob.flag & FQCFAIL != 0 {
                            old_score = 0;
                            new_score = 1;
                        } else {
                            old_score = 1;
                            new_score = 0;
                        }
                    } else {
                        let m = get_mate_score(ob);
                        if m == -1 {
                            eprintln!("samtools markdup: error, no ms score tag. Please run samtools fixmate on file first.\n");
                            return Err(());
                        }
                        old_score = self.score(bp) + m;
                        let m = get_mate_score(nb);
                        if m == -1 {
                            eprintln!("samtools markdup: error, no ms score tag. Please run samtools fixmate on file first.\n");
                            return Err(());
                        }
                        new_score = self.score(node) + m;
                    }
                    let mut tie_add = 0i64;
                    if new_score == old_score {
                        tie_add = if nb.qname() < ob.qname() { 1 } else { -1 };
                    }
                    let dup;
                    let orig;
                    if new_score + tie_add > old_score {
                        dup = bp;
                        let bdc = self.kl.nodes[bp].dc;
                        self.kl.nodes[node].dc += bdc;
                        if p.check_chain {
                            self.kl.append(node, bp);
                            self.kl.set_original(bp, node);
                        }
                        self.pair_hash.insert(hkey(&pair_key), node);
                        orig = node;
                    } else {
                        if p.check_chain {
                            if let (Some(_), Some(nd)) = (self.kl.duplicate(bp), self.kl.duplicate(node)) {
                                self.kl.append(bp, nd);
                            }
                            self.kl.share_duplicates(node, bp);
                            self.kl.set_duplicate(bp, node);
                            self.kl.set_original(node, bp);
                        }
                        dup = node;
                        self.kl.nodes[bp].dc += 1;
                        orig = bp;
                    }
                    self.mark_duplicates(orig, dup, rg, true)?;
                    self.stats[rg].duplicate += 1;
                }
            }
        } else {
            let mut w = self.warn_bc;
            let single_key = make_single_key(p, &self.kl.nodes[node].b, rg as i32, &mut w);
            self.warn_bc = w;
            self.stats[rg].single += 1;
            let e = &mut self.kl.nodes[node];
            e.pos = single_key.this_coord;
            e.key = single_key;
            e.own_orientation = single_key.orientation;
            let sk = hkey(&single_key);
            match self.single_hash.get(&sk).copied() {
                None => {
                    self.single_hash.insert(sk, node);
                    self.kl.nodes[node].in_single_hash = true;
                }
                Some(bp) => {
                    if has_mate(&self.kl.nodes[bp].b) {
                        if p.check_chain {
                            self.kl.share_duplicates(node, bp);
                            self.kl.set_duplicate(bp, node);
                            self.kl.set_original(node, bp);
                        }
                        self.kl.nodes[bp].dc += 1;
                        self.mark_duplicates(bp, node, rg, false)?;
                    } else {
                        let old_score = self.score(bp);
                        let new_score = self.score(node);
                        let (dup, orig);
                        if new_score > old_score {
                            dup = bp;
                            let bdc = self.kl.nodes[bp].dc;
                            self.kl.nodes[node].dc += bdc;
                            if p.check_chain {
                                self.kl.set_duplicate(node, bp);
                                self.kl.set_original(bp, node);
                            }
                            self.single_hash.insert(hkey(&single_key), node);
                            orig = node;
                        } else {
                            if p.check_chain {
                                self.kl.share_duplicates(node, bp);
                                self.kl.set_duplicate(bp, node);
                                self.kl.set_original(node, bp);
                            }
                            self.kl.nodes[bp].dc += 1;
                            dup = node;
                            orig = bp;
                        }
                        self.mark_duplicates(orig, dup, rg, false)?;
                    }
                    self.stats[rg].single_dup += 1;
                }
            }
        }
        Ok(())
    }
}

fn memcmp(a: &[u8], b: &[u8]) -> i32 {
    for (x, y) in a.iter().zip(b) {
        if x != y {
            return *x as i32 - *y as i32;
        }
    }
    0
}

/// The platform's qsort with a comparator over `list` (its order for equal elements is libc's).
pub fn libc_qsort<T>(list: &mut [T], cmp: &dyn Fn(&T, &T) -> i32) {
    unsafe extern "C" {
        fn qsort(base: *mut std::ffi::c_void, n: usize, size: usize, compar: extern "C" fn(*const std::ffi::c_void, *const std::ffi::c_void) -> i32);
    }
    // Sort an index array with qsort (the comparator reaches the list through a thread-local), then permute.
    thread_local! {
        static CTX: std::cell::Cell<(*const (), *const ())> = const { std::cell::Cell::new((std::ptr::null(), std::ptr::null())) };
    }
    extern "C" fn tramp(a: *const std::ffi::c_void, b: *const std::ffi::c_void) -> i32 {
        CTX.with(|c| {
            let (f, _) = c.get();
            // SAFETY: set below for the duration of the qsort call.
            let f = unsafe { &*(f as *const &dyn Fn(usize, usize) -> i32) };
            let (ia, ib) = unsafe { (*(a as *const usize), *(b as *const usize)) };
            f(ia, ib)
        })
    }
    let n = list.len();
    if n < 2 {
        return;
    }
    let mut idx: Vec<usize> = (0..n).collect();
    let by_idx = |a: usize, b: usize| cmp(&list[a], &list[b]);
    let r: &dyn Fn(usize, usize) -> i32 = &by_idx;
    CTX.with(|c| c.set((&r as *const &dyn Fn(usize, usize) -> i32 as *const (), std::ptr::null())));
    // SAFETY: idx is a live array of n usizes; tramp only reads them.
    unsafe {
        qsort(idx.as_mut_ptr() as *mut std::ffi::c_void, n, std::mem::size_of::<usize>(), tramp);
    }
    CTX.with(|c| c.set((std::ptr::null(), std::ptr::null())));
    // Apply the permutation.
    let mut taken: Vec<Option<T>> = Vec::with_capacity(n);
    // SAFETY-free permutation through swaps.
    let _ = &mut taken;
    let mut pos: Vec<usize> = vec![0; n];
    for (new_i, &old_i) in idx.iter().enumerate() {
        pos[old_i] = new_i;
    }
    for i in 0..n {
        while pos[i] != i {
            let j = pos[i];
            list.swap(i, j);
            pos.swap(i, j);
        }
    }
}

fn open_tmp(p: &Param) -> Result<TmpFile, ()> {
    TmpFile::create(&p.prefix).map_err(|e| {
        eprintln!("{e}");
        eprintln!("samtools markdup: error, unable to open tmp file {}.\n", p.prefix);
    })
}

fn usage() -> i32 {
    crate::usage::print(&crate::usage::markdup(), false, 1)
}

pub fn markdup_main(args: &[Vec<u8>]) -> i32 {
    markdup_with(args, std::env::var_os("SAMTOOLS_RS_MARKDUP_MEM"))
}

/// markdup with `mem` as SAMTOOLS_RS_MARKDUP_MEM.
fn markdup_with(args: &[Vec<u8>], mem: Option<std::ffi::OsString>) -> i32 {
    let mut longs = global_longs(b'@' as i32, b'O' as i32);
    longs.extend(crate::alnout::AlsoOpts::longs());
    longs.extend([
        lo("include-fails", No, 1001),
        lo("no-PG", No, 1002),
        lo("mode", Required, b'm' as i32),
        lo("no-multi-dup", No, 1003),
        lo("read-coords", Required, 1004),
        lo("coords-order", Required, 1005),
        lo("barcode-tag", Required, 1006),
        lo("barcode-name", No, 1007),
        lo("barcode-rgx", Required, 1008),
        lo("use-read-groups", No, 1009),
        lo("json", No, 1010),
        lo("duplicate-count", No, 1011),
        lo("move-umi-to-tag", No, 1012),
        lo("umi-separator", Required, 1013),
    ]);
    let p = match getopt_long(args, "rsl:StT:O:@:f:d:cm:u", &longs) {
        Ok(p) => p,
        Err(_) => return usage(),
    };
    let s = |a: &[u8]| String::from_utf8_lossy(a).into_owned();
    let atoi = |a: &[u8]| crate::getopt::strtol(a, 10).0 as i32;
    let mut param = Param {
        remove_dups: false,
        max_length: 300,
        do_stats: false,
        supp: false,
        tag: false,
        opt_dist: 0,
        no_pg: false,
        clear: false,
        mode_seq: false,
        write_index: false,
        include_fails: false,
        check_chain: true,
        stats_file: None,
        arg_list: crate::arg_list(),
        out_fn: String::new(),
        rgx: None,
        rgx_x: 0,
        rgx_y: 0,
        rgx_t: 0,
        barcode: None,
        bc_rgx: None,
        read_groups: false,
        json: false,
        dc: false,
        move_umi: false,
        umi_sep: b':',
        prefix: String::new(),
        mem: None,
    };
    let mut tmpprefix = String::new();
    let mut uncompressed = false;
    let mut regex: Option<Vec<u8>> = None;
    let mut bc_regex: Option<Vec<u8>> = None;
    let mut regex_order: Vec<u8> = b"txy".to_vec();
    let mut bc_name = false;
    let mut out_fmt: Option<bool> = None;
    // -O cram, and whether -O was given (it overrides the file name's extension, as sam_open_format's format does)
    let (mut out_cram, mut o_given) = (false, false);
    let mut oo = OutOpts::default();
    let mut nthreads = 0usize;
    let mut reference: Option<String> = None;
    let mut filter: Option<Vec<u8>> = None;
    // --reference is also an output option (sam_opts.c adds reference= to ga.out): a CRAM output's reference
    let mut out_ref: Option<String> = None;
    let mut also_opts = crate::alnout::AlsoOpts::default();
    for (c, a) in p.opts {
        let a = a.unwrap_or_default();
        match c {
            c if c == b'r' as i32 => param.remove_dups = true,
            c if c == b'l' as i32 => param.max_length = atoi(&a),
            c if c == b's' as i32 => param.do_stats = true,
            c if c == b'T' as i32 => tmpprefix.push_str(&s(&a)),
            c if c == b'S' as i32 => param.supp = true,
            c if c == b't' as i32 => param.tag = true,
            c if c == b'f' as i32 => {
                param.stats_file = Some(s(&a));
                param.do_stats = true;
            }
            c if c == b'd' as i32 => param.opt_dist = atoi(&a),
            c if c == b'c' as i32 => param.clear = true,
            c if c == b'm' as i32 => {
                if a == b"t" {
                    param.mode_seq = false;
                } else if a == b"s" {
                    param.mode_seq = true;
                } else {
                    eprintln!("samtools markdup: error, unknown mode '{}'.\n", s(&a));
                    return usage();
                }
            }
            c if c == b'u' as i32 => uncompressed = true,
            1001 => param.include_fails = true,
            1002 => param.no_pg = true,
            1003 => param.check_chain = false,
            1004 => regex = Some(a),
            1005 => regex_order = a,
            1006 => param.barcode = Some([a.first().copied().unwrap_or(0), a.get(1).copied().unwrap_or(0)]),
            1007 => bc_name = true,
            1008 => {
                bc_name = true;
                bc_regex = Some(a);
            }
            1009 => param.read_groups = true,
            1010 => {
                param.json = true;
                param.do_stats = true;
            }
            1011 => param.dc = true,
            1012 => param.move_umi = true,
            1013 => param.umi_sep = a.first().copied().unwrap_or(0),
            2007 => param.write_index = true,
            c if c == b'@' as i32 => match crate::getopt::parse_int(&a) {
                Some(v) => nthreads = v.max(0) as usize,
                None => return usage(),
            },
            c if c == b'O' as i32 => {
                if oo.output_fmt(&a).is_err() {
                    return usage();
                }
                o_given = true;
                out_cram = crate::alnout::fmt_name(&a).eq_ignore_ascii_case(b"cram");
                match parse_out_fmt(&a) {
                    Some(f) => out_fmt = Some(f),
                    None if out_cram => out_fmt = None,
                    None => {
                        eprintln!("samtools markdup: output format not supported by this port");
                        return 1;
                    }
                }
            }
            2004 if oo.output_fmt_option(&a).is_err() => return usage(),
            2002 => match crate::alnout::input_fmt_option("markdup", &a, &mut reference, &mut filter) {
                Ok(()) => {}
                Err(crate::alnout::InOptErr::Bad) => return usage(),
                Err(crate::alnout::InOptErr::Unsupported) => return 1,
            },
            2005 => {
                reference = Some(s(&a));
                out_ref = Some(s(&a));
            }
            2008 if !crate::hts::parse_verbosity(&a) => return usage(),
            3001..=3003 => {
                also_opts.take(c, &a);
            }
            2004 | 2008 => {}
            // --input-fmt too: '-' in SAM_OPT_GLOBAL_OPTIONS, getopt_long's '?'
            _ => return usage(),
        }
    }
    if p.operands.len() < 2 {
        return usage();
    }
    if param.barcode.is_some() && bc_name {
        eprintln!("samtools markdup: error, cannot specify --barcode-tag and --barcode-name (or --barcode-rgx) at same time.\n");
        return 1;
    }
    if param.move_umi && !bc_name {
        eprintln!("samtools markdup: error, --move-umi-to-tag requires --barcode-name or --barcode-rgx.\n");
        return 1;
    }
    if param.move_umi && param.barcode.is_some() {
        eprintln!("samtools markdup: error, --move-umi-to-tag cannot be used with --barcode-tag (UMI is already in a tag).\n");
        return 1;
    }
    if param.opt_dist < 0 {
        param.opt_dist = 0;
    }
    if param.max_length < 0 {
        param.max_length = 300;
    }
    if let Some(r) = &regex {
        let o = &regex_order;
        let st = |k: &[u8]| o.starts_with(k);
        if st(b"txy") || st(b"tyx") {
            (param.rgx_t, param.rgx_x, param.rgx_y) = (1, 2, 3);
        } else if st(b"xyt") || st(b"yxt") {
            (param.rgx_x, param.rgx_y, param.rgx_t) = (1, 2, 3);
        } else if st(b"xty") || st(b"ytx") {
            (param.rgx_x, param.rgx_t, param.rgx_y) = (1, 2, 3);
        } else if st(b"xy") || st(b"yx") {
            (param.rgx_x, param.rgx_y, param.rgx_t) = (1, 2, 0);
        } else {
            eprintln!("samtools markdup: error,  could not recognise regex coordinate order \"{}\".\n", s(o));
            return 1;
        }
        match Re::new(r) {
            Some(re) => param.rgx = Some(re),
            None => {
                eprintln!("samtools markdup: error, regex fail");
                return 1;
            }
        }
    }
    if bc_name {
        let rgx: &[u8] = bc_regex.as_deref().unwrap_or(b"[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:([!-?A-~]+)");
        match Re::new(rgx) {
            Some(re) => param.bc_rgx = Some(re),
            None => {
                eprintln!("samtools markdup: error, barcode regex fail");
                return 1;
            }
        }
    }
    if let Some(v) = mem {
        param.mem = mem_size(&v);
        if param.mem.is_none() {
            eprintln!("samtools markdup: error, SAMTOOLS_RS_MARKDUP_MEM={} is not a size (bytes, or a number and K, M or G).\n", v.to_string_lossy());
            return 1;
        }
    }
    let fn_in = s(&p.operands[0]);
    let fn_out = s(&p.operands[1]);
    let also_out = also_opts.path.as_deref().unwrap_or("-");
    if [fn_out.as_str(), also_out].iter().any(|o| crate::alnout::output_is_input("markdup", o, [fn_in.as_str()])) {
        return 1;
    }
    let mut rd = match AlnIn::open_ref(&fn_in, nthreads, reference.as_deref()) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("samtools markdup: error, failed to open \"{fn_in}\" for input: {}", crate::hts::strerror_text(match &e { crate::samin::OpenErr::Io(e) => e.raw_os_error().unwrap_or(2) }));
            return 1;
        }
    };
    rd.set_filter(filter.as_deref());
    if nthreads > 0 {
        rd.set_cram_threads(nthreads, crate::cram::qsize_pool(nthreads));
    }
    // wmode "w"[0]"b", the last letter replaced by the extension's: .sam gives SAM, anything else BAM.
    let ext = crate::alnout::ext_is_bam(&fn_out);
    let bam = out_fmt.unwrap_or(ext != Some(false));
    let level = if uncompressed { Some(0) } else { None };
    // CRAM: -O cram, or with no -O a .cram name (sam_open_mode's extension)
    let cram = out_cram || (!o_given && crate::alnout::ext_is_cram(&fn_out));
    let opened = if cram {
        AlnOut::open_cram(&fn_out, level, nthreads, &oo, out_ref.clone())
    } else {
        AlnOut::open_opts(&fn_out, bam, level, nthreads, &oo).map_err(|e| crate::alnout::open_error(&fn_out, &e))
    };
    let mut out = match opened {
        Ok(o) => o,
        Err(e) => {
            eprintln!("samtools markdup: error, failed to open \"{fn_out}\" for output: {e}");
            return 1;
        }
    };
    if tmpprefix.is_empty() {
        tmpprefix = if fn_out != "-" { format!("{fn_out}.") } else { ".".to_string() };
    }
    if std::fs::metadata(&tmpprefix).map(|m| m.is_dir()).unwrap_or(false) && !tmpprefix.ends_with('/') {
        tmpprefix.push('/');
    }
    let t = (std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0) as u32) % 10000;
    tmpprefix.push_str(&format!("samtools.{}.{}.tmp", std::process::id(), t));
    param.prefix = tmpprefix;
    param.out_fn = fn_out.clone();
    // --rs-also-output: the same header and records into a second file (this port only)
    let mut also = match crate::alnout::AlsoOut::open("markdup", &also_opts, nthreads, out_ref.clone(), param.write_index) {
        Ok(a) => a,
        Err(()) => return 1,
    };
    let mut q = crate::alnout::RecQueue::new(&out, nthreads);
    let mut ret = mark_duplicates(&mut param, &mut rd, &mut out, &mut q, &mut also);
    // The records still queued, as close would write them.
    let flushed = q.flush(&mut out);
    let closed = if flushed.is_err() {
        let _ = out.close();
        Err(())
    } else if ret == 0 {
        out.close_index()
    } else {
        out.close().map(|_| false)
    };
    let indexed = match closed {
        Ok(i) => i,
        Err(()) => {
            eprintln!("samtools markdup: error closing output file.\n");
            ret = 1;
            false
        }
    };
    // sam_idx_save at the end of bam_mark_duplicates: the index of the written file (built as it was written, else
    // from the file).
    if ret == 0 && param.write_index && !indexed {
        if let Some(idx) = crate::alnout::auto_index(&fn_out, true, true) {
            if crate::alnout::save_index("markdup: error, writing index failed", &fn_out, &idx, nthreads).is_err() {
                return 1;
            }
        }
    }
    // the second output (--rs-also-output) closed after the first, its index written as the first one's
    if let Some(a) = also.take()
        && a.close("markdup: error, writing index failed").is_err()
    {
        ret = 1;
    }
    ret
}

fn write_stats(out: &mut Vec<u8>, title: Option<(&str, &[u8])>, st: &Stats) {
    let els = estimate_library_size(st.pair as u64, st.duplicate as u64, st.optical as u64);
    if let Some((t, c)) = title {
        out.extend_from_slice(t.as_bytes());
        out.extend_from_slice(c);
        out.push(b'\n');
    }
    out.extend_from_slice(
        format!(
            "READ: {}\nWRITTEN: {}\nEXCLUDED: {}\nEXAMINED: {}\nPAIRED: {}\nSINGLE: {}\nDUPLICATE PAIR: {}\nDUPLICATE SINGLE: {}\nDUPLICATE PAIR OPTICAL: {}\nDUPLICATE SINGLE OPTICAL: {}\nDUPLICATE NON PRIMARY: {}\nDUPLICATE NON PRIMARY OPTICAL: {}\nDUPLICATE PRIMARY TOTAL: {}\nDUPLICATE TOTAL: {}\nESTIMATED_LIBRARY_SIZE: {}\n",
            st.reading,
            st.writing,
            st.excluded,
            st.examined,
            st.pair,
            st.single,
            st.duplicate,
            st.single_dup,
            st.optical,
            st.single_optical,
            st.np_duplicate,
            st.np_opt_duplicate,
            st.single_dup + st.duplicate,
            st.single_dup + st.duplicate + st.np_duplicate,
            els as i64
        )
        .as_bytes(),
    );
}

fn write_json_stats(out: &mut Vec<u8>, off: &str, group: Option<&[u8]>, st: &Stats, end: &str) {
    let els = estimate_library_size(st.pair as u64, st.duplicate as u64, st.optical as u64);
    if let Some(g) = group {
        out.extend_from_slice(format!("{off}\"READ GROUP\": \"{}\",\n", String::from_utf8_lossy(g)).as_bytes());
    }
    let rows: [(&str, i64); 15] = [
        ("READ", st.reading),
        ("WRITTEN", st.writing),
        ("EXCLUDED", st.excluded),
        ("EXAMINED", st.examined),
        ("PAIRED", st.pair),
        ("SINGLE", st.single),
        ("DUPLICATE PAIR", st.duplicate),
        ("DUPLICATE SINGLE", st.single_dup),
        ("DUPLICATE PAIR OPTICAL", st.optical),
        ("DUPLICATE SINGLE OPTICAL", st.single_optical),
        ("DUPLICATE NON PRIMARY", st.np_duplicate),
        ("DUPLICATE NON PRIMARY OPTICAL", st.np_opt_duplicate),
        ("DUPLICATE PRIMARY TOTAL", st.single_dup + st.duplicate),
        ("DUPLICATE TOTAL", st.single_dup + st.duplicate + st.np_duplicate),
        ("ESTIMATED_LIBRARY_SIZE", els as i64),
    ];
    for (i, (k, v)) in rows.iter().enumerate() {
        if i < 14 {
            out.extend_from_slice(format!("{off}\"{k}\": {v},\n").as_bytes());
        } else {
            out.extend_from_slice(format!("{off}\"{k}\": {v}").as_bytes());
        }
    }
    out.extend_from_slice(end.as_bytes());
}

fn coverage_equation(x: f64, c: f64, n: f64) -> f64 {
    c / x - 1.0 + (-n / x).exp()
}

fn estimate_library_size(paired_reads: u64, paired_dup: u64, optical: u64) -> u64 {
    let mut est = 0u64;
    let non_optical_pairs = paired_reads.wrapping_sub(optical) / 2;
    let unique_pairs = paired_reads.wrapping_sub(paired_dup) / 2;
    let duplicate_pairs = paired_dup.wrapping_sub(optical) / 2;
    if non_optical_pairs != 0 && duplicate_pairs != 0 && unique_pairs != 0 && non_optical_pairs > duplicate_pairs {
        let mut m = 1.0f64;
        let mut mm = 100.0f64;
        let (u, n) = (unique_pairs as f64, non_optical_pairs as f64);
        if coverage_equation(m * u, u, n) < 0.0 {
            eprintln!("samtools markdup: warning, unable to calculate estimated library size.\n");
            return est;
        }
        while coverage_equation(mm * u, u, n) > 0.0 {
            mm *= 10.0;
        }
        for _ in 0..40 {
            let r = (m + mm) / 2.0;
            let v = coverage_equation(r * u, u, n);
            if v > 0.0 {
                m = r;
            } else if v < 0.0 {
                mm = r;
            } else {
                break;
            }
        }
        est = (unique_pairs as f64 * (m + mm) / 2.0) as u64;
    } else {
        eprintln!(
            "samtools markdup: warning, unable to calculate estimated library size. Read pairs {} should be greater than duplicate pairs {}, which should both be non zero.\n",
            non_optical_pairs as i64, duplicate_pairs as i64
        );
    }
    est
}

fn move_umi_to_tag(p: &Param, b: &mut Record) -> Result<(), ()> {
    let Some(re) = &p.bc_rgx else { return Ok(()) };
    let qn = b.qname().to_vec();
    let Some(m) = re.exec(&qn, 2) else { return Ok(()) };
    if m[1].0 == -1 {
        return Ok(());
    }
    let (bs, be) = (m[1].0 as usize, m[1].1 as usize);
    let umi = qn[bs..be].to_vec();
    if b.aux_update_str(*b"RX", &umi).is_err() {
        eprintln!("samtools markdup: error, unable to add RX tag.\n");
        return Err(());
    }
    let (mut rs, mut re_) = (bs, be);
    let l_qname = b.l_qname as usize;
    if rs > 0 && b.data[rs - 1] == p.umi_sep {
        rs -= 1;
    } else if re_ < l_qname - 1 && b.data[re_] == p.umi_sep {
        re_ += 1;
    }
    let delta = re_ - rs;
    if delta > 0 {
        let old_l_qname = l_qname;
        let old_ext = l_qname - b.l_extranul as usize;
        b.data.copy_within(re_..old_ext, rs);
        let new_ext = old_ext - delta;
        let new_l_qname = (new_ext + 3) & !3;
        let pad_delta = old_l_qname as isize - new_l_qname as isize;
        for i in new_ext..new_l_qname {
            b.data[i] = 0;
        }
        if pad_delta > 0 {
            b.data.drain(new_l_qname..old_l_qname);
            b.l_qname = new_l_qname as u16;
            b.l_extranul = (new_l_qname - new_ext) as u8;
        } else {
            b.l_extranul += delta as u8;
        }
    }
    Ok(())
}

fn mark_duplicates(param: &mut Param, rd: &mut AlnIn, out: &mut AlnOut, q: &mut crate::alnout::RecQueue, also: &mut Option<crate::alnout::AlsoOut>) -> i32 {
    let mut h: Header = match rd.read_header() {
        Ok(h) => h,
        Err(()) => {
            eprintln!("samtools markdup: error reading header\n");
            return 1;
        }
    };
    let so = h.hrecs_mut().ok().and_then(|hr| hr.find_type_id(b"HD", None, b"").and_then(|hd| hr.tag_value(hd, b"SO")));
    if so.as_deref() == Some(&b"queryname"[..]) {
        eprintln!("samtools markdup: error, queryname sorted, must be sorted by coordinate.\n");
        return 1;
    }
    if !param.no_pg && h.add_pg_line(Some(&param.arg_list)).is_err() {
        eprintln!("samtools markdup: warning, unable to add @PG line to header.\n");
    }
    if param.write_index {
        out.index_on_the_fly(&param.out_fn, h.names.len());
    }
    if out.header(&h).is_err() {
        eprintln!("samtools markdup: error writing header.\n");
        return 1;
    }
    if param.write_index {
        match out.cram_auto_index(&param.out_fn) {
            Some(Ok(())) => {}
            Some(Err(())) => return 1,
            None if crate::alnout::auto_index(&param.out_fn, out.is_bgzf(), true).is_none() => return 1,
            None => {}
        }
    }
    if let Some(a) = also.as_mut()
        && a.header(&h).is_err()
    {
        return 1;
    }
    // Read groups: RG IDs in header order, numbered from 1.
    let mut rg_ids: HashMap<Vec<u8>, usize> = HashMap::new();
    let mut rg_names: Vec<Vec<u8>> = Vec::new();
    let mut num_groups = 0usize;
    if param.read_groups {
        let mut ok = true;
        if let Ok(hr) = h.hrecs_mut() {
            let n = hr.count_lines(b"RG");
            if n == 0 {
                eprintln!("samtools markdup: error, no read groups found.\n");
                ok = false;
            }
            for i in 0..n {
                let id = hr.find_type_pos(b"RG", i).and_then(|l| hr.tag_value(l, b"ID"));
                match id {
                    Some(id) => {
                        if rg_ids.contains_key(&id) {
                            eprintln!("samtools markdup: error, duplicate read group ids {}.Read groups will not be used\n", String::from_utf8_lossy(&id));
                            ok = false;
                            break;
                        }
                        rg_ids.insert(id.clone(), i + 1);
                        rg_names.push(id);
                    }
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            num_groups = n;
        }
        if !ok {
            eprintln!("samtools markdup: error, read groups will not be used.\n");
            param.read_groups = false;
            num_groups = 0;
        }
    }
    if param.check_chain && !(param.tag || param.opt_dist != 0) {
        param.check_chain = false;
    }
    let p: &Param = param;
    let mut st = State {
        p,
        // Not dropped: the process is about to end, and a deep position leaves millions of nodes to free one by one.
        kl: std::mem::ManuallyDrop::new(KList::new()),
        pair_hash: KeyMap::default(),
        single_hash: KeyMap::default(),
        dup_hash: HashMap::new(),
        stats: vec![Stats::default(); num_groups + 1],
        warn_bc: 0,
        warn_opt: 0,
    };
    let mut in_read = st.kl.pushp();
    let mut tmp: Option<TmpFile> = None;
    if p.supp {
        match open_tmp(p) {
            Ok(t) => tmp = Some(t),
            Err(()) => return 1,
        }
    }
    let mut spill = p.mem.map(|limit| Spill { limit, held: 0, next: in_read, file: None, back: Held::default() });
    let pchain = p.check_chain;
    let mut prev_tid: i32 = 0;
    let mut prev_coord: i64 = 0;
    let mut dup_list: Vec<Check> = Vec::new();
    let mut exclude: u16 = 0;
    let write_rec = |st: &mut State, node: usize, tmp: &mut Option<TmpFile>, out: &mut AlnOut, q: &mut crate::alnout::RecQueue, also: &mut Option<crate::alnout::AlsoOut>, h: &Header| -> Result<(), ()> {
        let p = st.p;
        let rg = st.kl.nodes[node].read_group as usize;
        if p.dc && st.kl.nodes[node].b.flag & FDUP == 0 {
            let dc = st.kl.nodes[node].dc as i64;
            let _ = st.kl.nodes[node].b.aux_update_int(*b"dc", dc);
        }
        if p.move_umi {
            move_umi_to_tag(p, &mut st.kl.nodes[node].b)?;
        }
        if let Some(t) = tmp.as_mut() {
            t.push(&st.kl.nodes[node].b).map_err(|_| eprintln!("samtools markdup: error, writing temp output failed on final write.\n"))?;
        } else if also.as_mut().is_some_and(|a| a.write(h, &st.kl.nodes[node].b).is_err()) || q.write(out, h, &mut st.kl.nodes[node].b).is_err() {
            eprintln!("samtools markdup: error, writing output failed on final write.\n");
            return Err(());
        }
        st.stats[rg].writing += 1;
        Ok(())
    };
    let st_chain = |st: &mut State, node: usize, list: &mut Vec<Check>| -> Result<(), ()> {
        if pchain && !st.kl.nodes[node].dup_checked && (st.kl.nodes[node].original.is_some() || st.kl.nodes[node].duplicate.is_some()) {
            if st.find_duplicate_chains(node, list).is_err() {
                eprintln!("samtools markdup: error, duplicate checking failed.\n");
                return Err(());
            }
        }
        Ok(())
    };
    loop {
        let r = rd.read(&h, &mut st.kl.nodes[in_read].b);
        match r {
            Ok(true) => {}
            Ok(false) => break,
            Err(_) => {
                eprintln!("samtools markdup: error, truncated input file.\n");
                return 1;
            }
        }
        let (tid, pos) = (st.kl.nodes[in_read].b.tid, st.kl.nodes[in_read].b.pos);
        if tid >= 0 && (tid < prev_tid || (tid == prev_tid && pos < prev_coord)) {
            eprintln!("samtools markdup: error, not in coordinate sorted order.\n");
            return 1;
        }
        prev_coord = pos;
        prev_tid = tid;
        {
            let e = &mut st.kl.nodes[in_read];
            e.pos = pos;
            e.key = Key { this_ref: tid + 1, ..Key::default() };
            e.in_pair_hash = false;
            e.in_single_hash = false;
            e.duplicate = Chained::NONE;
            e.original = Chained::NONE;
            e.dup_checked = false;
            e.read_group = 0;
            e.dc = 1;
        }
        if p.read_groups
            && let Some(s) = st.kl.nodes[in_read].b.aux_find(*b"RG")
            && let Some(rg) = st.kl.nodes[in_read].b.aux_z(s)
            && let Some(&g) = rg_ids.get(rg)
        {
            st.kl.nodes[in_read].read_group = g as u32;
        }
        if let Some(sp) = &mut spill {
            let e = &mut st.kl.nodes[in_read];
            e.size = 80 + e.b.data.len() as u32;
            sp.held += e.size as usize;
        }
        let rg = st.kl.nodes[in_read].read_group as usize;
        st.stats[rg].reading += 1;
        if p.clear && st.kl.nodes[in_read].b.flag & FDUP != 0 {
            let b = &mut st.kl.nodes[in_read].b;
            b.flag ^= FDUP;
            if let Some(s) = b.aux_find(*b"dt") {
                b.aux_del(s);
            }
            if let Some(s) = b.aux_find(*b"do") {
                b.aux_del(s);
            }
        }
        exclude |= FSECONDARY | FSUPP | FUNMAP | if p.include_fails { 0 } else { FQCFAIL };
        if st.kl.nodes[in_read].b.flag & exclude == 0 {
            st.stats[rg].examined += 1;
            if st.test_for_duplication(in_read).is_err() {
                return 1;
            }
        } else {
            st.stats[rg].excluded += 1;
        }
        // write_out_of_scope_reads
        loop {
            let rq = st.kl.head;
            if rq == st.kl.tail {
                break;
            }
            let e = &st.kl.nodes[rq];
            if e.pos + p.max_length as i64 > prev_coord && e.key.this_ref == prev_tid + 1 && (prev_tid != -1 || prev_coord != -1) {
                break;
            }
            if st_chain(&mut st, rq, &mut dup_list).is_err() || st.take_back(&mut spill, rq).is_err() {
                return 1;
            }
            if (!p.remove_dups || st.kl.nodes[rq].b.flag & FDUP == 0) && write_rec(&mut st, rq, &mut tmp, out, q, also, &h).is_err() {
                return 1;
            }
            st.let_go(&mut spill, rq);
            let e = &st.kl.nodes[rq];
            if e.in_pair_hash {
                st.pair_hash.remove(&hkey(&e.key));
            }
            if e.in_single_hash {
                st.single_hash.remove(&hkey(&e.own_key()));
            }
            st.kl.shift();
        }
        in_read = st.kl.pushp();
        let e = &mut st.kl.nodes[in_read];
        e.aside = false;
        crate::alnout::RecQueue::renew(&mut e.b);
        if let Some(sp) = &mut spill
            && sp.held > sp.limit
            && st.put_aside(sp, in_read).is_err()
        {
            return 1;
        }
    }
    // write_out_end_of_list: the last slot is a fresh, empty record, or, when an input filter passed over the file's
    // last records, the last of those. samtools 1.25 takes it for a read and writes it, and so does the port; from BAM
    // input it has no tags any more, and is only written as SAM without -S (samtools#2464; NOTES.md, Deliberate
    // differences).
    if let AlnIn::Bam(_) = rd {
        let b = &mut st.kl.nodes[in_read].b;
        if matches!(out, AlnOut::Sam(_) | AlnOut::SamGz(..)) && tmp.is_none() && !b.data.is_empty() {
            let n = b.aux_off();
            b.data.truncate(n);
        } else {
            b.data.clear();
        }
    }
    loop {
        let rq = st.kl.head;
        if rq == st.kl.tail {
            break;
        }
        if st.kl.nodes[rq].aside || !st.kl.nodes[rq].b.data.is_empty() {
            if st_chain(&mut st, rq, &mut dup_list).is_err() || st.take_back(&mut spill, rq).is_err() {
                return 1;
            }
            if (!p.remove_dups || st.kl.nodes[rq].b.flag & FDUP == 0) && write_rec(&mut st, rq, &mut tmp, out, q, also, &h).is_err() {
                return 1;
            }
            st.let_go(&mut spill, rq);
        }
        st.kl.shift();
    }
    if let Some(mut t) = tmp {
        let mut b = Record::default();
        loop {
            match t.pop(&mut b) {
                Ok(true) => {}
                Ok(false) => break,
                Err(_) => {
                    eprintln!("samtools markdup: error, failed to read tmp file.\n");
                    return 1;
                }
            }
            if b.flag & (FSUPP | FUNMAP | FSECONDARY) != 0
                && let Some(d) = st.dup_hash.get(b.qname())
            {
                b.flag |= FDUP;
                st.stats[d.read_group].np_duplicate += 1;
                if p.tag
                    && let Some(n) = &d.name
                    && b.aux_update_str(*b"do", n).is_err()
                {
                    eprintln!("samtools markdup: error, unable to append supplementary 'do' tag.\n");
                    return 1;
                }
                if p.opt_dist != 0 {
                    if d.ty != 0 {
                        let _ = b.aux_update_str(*b"dt", b"SQ");
                        st.stats[d.read_group].np_opt_duplicate += 1;
                    } else {
                        let _ = b.aux_update_str(*b"dt", b"LB");
                    }
                }
            }
            if !p.remove_dups || b.flag & FDUP == 0 {
                if p.dc
                    && b.flag & FDUP != 0
                    && let Some(s) = b.aux_find(*b"dc")
                {
                    b.aux_del(s);
                }
                if also.as_mut().is_some_and(|a| a.write(&h, &b).is_err()) || q.write(out, &h, &mut b).is_err() {
                    eprintln!("samtools markdup: error, writing final output failed.\n");
                    return 1;
                }
            }
        }
    }
    if st.warn_opt != 0 {
        eprintln!("samtools markdup: warning, number of failed attempts to get coordinates from read names = {}\n", st.warn_opt);
    }
    if st.warn_bc != 0 {
        eprintln!("samtools markdup: warning, number of failed attempts to get barcodes = {}\n", st.warn_bc);
    }
    if p.do_stats {
        let mut text = Vec::new();
        let mut total = st.stats[0];
        if p.read_groups {
            for s in &st.stats[1..=num_groups] {
                total.reading += s.reading;
                total.writing += s.writing;
                total.excluded += s.excluded;
                total.duplicate += s.duplicate;
                total.single += s.single;
                total.pair += s.pair;
                total.single_dup += s.single_dup;
                total.examined += s.examined;
                total.optical += s.optical;
                total.single_optical += s.single_optical;
                total.np_duplicate += s.np_duplicate;
                total.np_opt_duplicate += s.np_opt_duplicate;
            }
        }
        if !p.json {
            write_stats(&mut text, Some(("COMMAND: ", &p.arg_list)), &total);
            text.push(b'\n');
            if p.read_groups {
                if st.stats[0].reading != 0 {
                    write_stats(&mut text, Some(("READ GROUP: ", b"ungrouped")), &st.stats[0]);
                    text.push(b'\n');
                }
                for i in 0..num_groups {
                    write_stats(&mut text, Some(("READ GROUP: ", &rg_names[i])), &st.stats[i + 1]);
                    text.push(b'\n');
                }
            }
        } else {
            let (s4, s8, s12) = ("    ", "        ", "            ");
            text.extend_from_slice(b"{\n");
            text.extend_from_slice(format!("{s4}\"COMMAND\": \"").as_bytes());
            text.extend_from_slice(&p.arg_list);
            text.extend_from_slice(b"\",\n");
            write_json_stats(&mut text, s4, None, &total, if p.read_groups { ",\n" } else { "\n" });
            if p.read_groups {
                text.extend_from_slice(format!("{s4}\"READ GROUPS\": [\n").as_bytes());
                if st.stats[0].reading != 0 {
                    text.extend_from_slice(format!("{s8}{{\n").as_bytes());
                    write_json_stats(&mut text, s12, Some(b"ungrouped"), &st.stats[0], "\n");
                    text.extend_from_slice(format!("{s8}}},\n").as_bytes());
                }
                for i in 0..num_groups {
                    text.extend_from_slice(format!("{s8}{{\n").as_bytes());
                    write_json_stats(&mut text, s12, Some(&rg_names[i]), &st.stats[i + 1], "\n");
                    if i + 1 < num_groups {
                        text.extend_from_slice(format!("{s8}}},\n").as_bytes());
                    } else {
                        text.extend_from_slice(format!("{s8}}}\n").as_bytes());
                    }
                }
                text.extend_from_slice(format!("{s4}]\n").as_bytes());
            }
            text.extend_from_slice(b"}\n");
        }
        let mut done = false;
        if let Some(f) = &p.stats_file {
            match std::fs::File::create(f) {
                Ok(mut fh) => {
                    let _ = fh.write_all(&text);
                    done = true;
                }
                Err(_) => eprintln!("samtools markdup: warning, cannot write stats to {f}.\n"),
            }
        }
        if !done {
            let _ = std::io::stderr().write_all(&text);
        }
    }
    0
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run(dir: &std::path::Path, args: &[&str], sam: &str, mem: Option<&str>) -> String {
        let (i, o) = (dir.join("i.sam"), dir.join("o.sam"));
        std::fs::write(&i, sam).unwrap();
        let t = dir.join("t");
        let a: Vec<Vec<u8>> = ["markdup", "--no-PG", "-T", t.to_str().unwrap()]
            .iter()
            .chain(args)
            .chain(&[i.to_str().unwrap(), o.to_str().unwrap()])
            .map(|s| s.as_bytes().to_vec())
            .collect();
        assert_eq!(markdup_with(&a, mem.map(|m| m.into())), 0, "{args:?} {mem:?}");
        std::fs::read_to_string(&o).unwrap()
    }

    /// -S: supplementary reads marked as their primaries were, through the temporary file, which takes positions past
    /// 2^31 (BAM does not). The expected flags and tags are samtools 1.25's.
    #[test]
    fn supplementary_reads_through_the_temporary_file() {
        let read = |x: &str, flag: u32, pos: u64, mate: u64, q: &str, tags: &str| {
            format!("M:1:F:1:1:{x}\t{flag}\tc\t{pos}\t60\t10M\t=\t{mate}\t0\tACGTACGTAC\t{}\tMC:Z:10M\tms:i:{}{tags}\n", q.repeat(10), if q == "I" { 400 } else { 200 })
        };
        let p = 2500000000;
        let sa = "\tSA:Z:c,2500000050,+,10M,60,0;";
        let head = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:3000000000\n";
        let all = |d: u32, sq: &str, lb: &str| {
            let (near, far) = (("150:120", sq), ("9000:9000", lb));
            let mut s = head.to_string();
            s += &read("100:100", 99, p, p + 100, "I", "");
            for (x, t) in [near, far] {
                s += &read(x, 99 + d, p, p + 100, "5", &format!("{sa}{t}"));
            }
            for (x, t) in [near, far] {
                s += &read(x, 99 + 2048 + d, p + 50, p + 100, "5", t);
            }
            s += &read("100:100", 147, p + 100, p, "I", "");
            for (x, t) in [near, far] {
                s += &read(x, 147 + d, p + 100, p, "5", t);
            }
            s
        };
        let dir = std::env::temp_dir().join(format!("samtools-rs-markdup-s-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let out = run(&dir, &["-S", "-t", "-d", "100"], &all(0, "", ""), None);
        let left = std::fs::read_dir(&dir).unwrap().count();
        std::fs::remove_dir_all(&dir).unwrap();
        let do_ = "\tdo:Z:M:1:F:1:1:100:100";
        assert_eq!(out, all(1024, &format!("{do_}\tdt:Z:SQ"), &format!("{do_}\tdt:Z:LB")));
        assert_eq!(left, 2);
    }

    /// Chains of duplicates with a -l smaller than the soft clips (samtools#2468): reads written and then led to by the
    /// links. samtools reads freed memory and crashes on the first two inputs and never ends on the third, each the
    /// fewest reads that do it. The flags and tags are samtools 1.25's with -l 500, but for the last do tag of the second
    /// and the third, whose read samtools then finds to be a duplicate of the pair's original, gone here by then.
    #[test]
    fn a_max_length_smaller_than_the_soft_clips() {
        type Row = (&'static str, u32, u32, &'static str, &'static str, &'static str, u32, &'static str);
        // name, flag, position, CIGAR, the mate's position, tags; flag and do tag after
        let issue: &[Row] = &[
            ("a", 0, 10001, "1000M", "*\t0", "", 1024, "c"),
            ("b", 16, 10001, "1000M", "*\t0", "", 16, ""),
            ("c", 99, 10001, "1000M", "=\t20001", "\tMC:Z:1000M\tms:i:1000", 99, ""),
            ("d", 0, 10501, "1000M", "*\t0", "", 0, ""),
            ("e", 99, 10601, "600S400M", "=\t20001", "\tMC:Z:1000M\tms:i:10", 1123, "c"),
        ];
        let crash: &[Row] = &[
            ("read3:GGGA", 67, 1017, "100M", "=\t1185", "\tMC:Z:18S47M35S\tms:i:9000", 67, ""),
            ("M0:1:FC:1:1101:1057:5759", 179, 1017, "100M", "=\t1167", "\tMC:Z:100M\tms:i:2049", 1203, "read3:GGGA"),
            ("M0:1:FC:1:1101:1054:5972", 99, 1028, "11S89M", "=\t1167", "\tMC:Z:100M", 99, ""),
            ("M0:2:FC:1:1101:1762:2026", 89, 1028, "11S89M", "=\t1028", "", 1113, "M0:1:FC:1:1101:1057:5759"),
            ("M0:1:FC:1:1101:1015:4085", 131, 1030, "13S87M", "=\t1176", "\tMC:Z:9S52M39S", 131, ""),
        ];
        let endless: &[Row] = &[
            ("r5:1102:1118:3017", 131, 1000, "100M", "=\t1400", "\tMC:Z:100M\tms:i:9000", 131, ""),
            ("r8:1101:1587:2059", 97, 1000, "100M", "d\t1020", "\tMC:Z:85M15S", 97, ""),
            ("r9:1102:1051:2046", 611, 1000, "100M", "=\t1150", "", 611, ""),
            ("r13:1101:1105:2896", 1139, 1000, "100M", "=\t1400", "\tMC:Z:68M32S\tms:i:2072", 1139, "r5:1102:1118:3017"),
            ("r22:1101:1066:2111", 115, 1006, "6S94M", "=\t1400", "\tMC:Z:100M\tms:i:2090", 1139, "r5:1102:1118:3017"),
            ("r32:1102:3448:5617", 99, 1007, "7S91M2S", "=\t1016", "\tMC:Z:16S84M", 99, ""),
            ("r32:1102:3448:5617", 147, 1016, "16S84M", "=\t1007", "\tMC:Z:7S91M2S", 147, ""),
            ("r33:1101:1106:3675", 1107, 1019, "19S81M", "=\t1402", "\tMC:Z:2S98M", 1107, ""),
            ("r12:1101:1059:2041", 89, 1024, "24S76M", "=\t1024", "", 1113, "r13:1101:1105:2896"),
        ];
        let sam = |rows: &[Row], after: bool| {
            let mut s = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:100000\n@SQ\tSN:d\tLN:100000\n".to_string();
            for (name, before, pos, cigar, mate, tags, flag, original) in rows {
                s += &format!("{name}\t{}\tc\t{pos}\t60\t{cigar}\t{mate}\t0\t*\t*{tags}", if after { flag } else { before });
                if after && !original.is_empty() {
                    s += &format!("\tdo:Z:{original}\tdt:Z:LB");
                }
                s.push('\n');
            }
            s
        };
        let dir = std::env::temp_dir().join(format!("samtools-rs-markdup-l-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for (l, rows) in [("300", issue), ("10", crash), ("5", endless)] {
            for (threads, mem) in [("0", None), ("4", None), ("0", Some("1"))] {
                let out = run(&dir, &["-l", l, "-d", "100", "-t", "-@", threads], &sam(rows, false), mem);
                assert_eq!(out, sam(rows, true), "-l {l} -@ {threads} {mem:?}");
            }
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// Reads at a few positions: pairs in all orientations, clipped or not, single ones, mates unmapped or elsewhere,
    /// secondary and supplementary ones, QC failures, read groups, barcodes, marks and tags of an earlier run.
    fn deep() -> String {
        let mut x = 88172645463325252u64;
        let mut pick = move |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 20) % n
        };
        let mut rows: Vec<(u64, u64, String)> = Vec::new();
        for i in 0..700 {
            let lane = 1 + pick(2);
            let name = format!("M:1:F:{lane}:{}:{}:{}:{}", 1101 + pick(2), 1000 + pick(4) * 60, 2000 + pick(5) * 70, ["ACG", "TTT"][pick(2) as usize]);
            let name = if pick(12) == 0 { format!("r{i}") } else { name };
            let at = [1000, 1000, 1000, 1060, 1300][pick(5) as usize];
            let tags = ["\tRG:Z:g1\tBC:Z:AC", "\tRG:Z:g2\tBC:Z:AC", "\tBC:Z:GT", "\tRG:Z:none\tBC:i:4"][pick(4) as usize];
            let old = ["", "", "", "\tdt:Z:SQ", "\tdo:Z:old\tdt:Z:LB", "\tdt:Z:LB\tdo:Z:longer:than:most:names:are:1", "\tdc:i:70000"][pick(7) as usize];
            let add = if old.is_empty() { 0 } else { 1024 } + if pick(25) == 0 { 512 } else { 0 };
            let mut end = |clip: u64| (["30M", "6S24M", "24M6S"][clip as usize], ["#", ":", "F"].map(|q| q.repeat(pick(11) as usize)).concat());
            let (kind, c1, c2) = (i % 10, i / 10 % 3, i / 30 % 3);
            let ((cig1, mut q1), (cig2, mut q2)) = (end(c1), end(c2));
            for q in [&mut q1, &mut q2] {
                while q.len() < 30 {
                    q.push('5');
                }
            }
            let score = |q: &str| q.bytes().filter(|&c| c >= 48).map(|c| c as u64 - 33).sum::<u64>();
            let seq = "ACGTTGCAAC".repeat(3);
            let start = |c: u64, p: u64| if c == 1 { p + 6 } else { p };
            let p1 = start(c1, at);
            match kind {
                0 => rows.push((1, p1, format!("{name}\t{}\tc\t{p1}\t60\t{cig1}\t*\t0\t0\t{seq}\t{q1}{tags}{old}", [0, 16][pick(2) as usize] + add))),
                1 => {
                    rows.push((1, p1, format!("{name}\t{}\tc\t{p1}\t60\t{cig1}\t=\t{p1}\t0\t{seq}\t{q1}{tags}{old}", 73 + add)));
                    rows.push((1, p1, format!("{name}\t133\tc\t{p1}\t0\t*\t=\t{p1}\t0\t{seq}\t{q2}{tags}")));
                }
                _ => {
                    let (r1, r2) = [(0, 16), (0, 16), (16, 0), (0, 0), (16, 16)][pick(5) as usize];
                    let (first, second) = if pick(3) == 0 { (128, 64) } else { (64, 128) };
                    let (c, t2) = if kind == 2 { ("d", 2) } else { ("c", 1) };
                    let p2 = start(c2, at + [0, 40, 40, 200][pick(4) as usize]);
                    let (m1, m2) = if t2 == 1 { ("=", "=") } else { ("d", "c") };
                    let more = ["", "", "", "\tSA:Z:c,1100,+,15M15S,60,0;", "\tXA:Z:d,+500,30M,1;"][pick(5) as usize];
                    rows.push((1, p1, format!("{name}\t{}\tc\t{p1}\t60\t{cig1}\t{m1}\t{p2}\t0\t{seq}\t{q1}{tags}\tMC:Z:{cig2}{old}\tms:i:{}{more}", 1 + r1 + r2 * 2 + first + add, score(&q2))));
                    rows.push((t2, p2, format!("{name}\t{}\t{c}\t{p2}\t60\t{cig2}\t{m2}\t{p1}\t0\t{seq}\t{q2}{tags}{old}\tMC:Z:{cig1}\tms:i:{}", 1 + r2 + r1 * 2 + second + add, score(&q1))));
                    if more.len() > 30 {
                        let p = at + 100;
                        rows.push((1, p, format!("{name}\t{}\tc\t{p}\t60\t15S15M\t{m1}\t{p2}\t0\t{seq}\t{q1}{tags}\tMC:Z:{cig2}", 1 + first + [2048, 256][pick(2) as usize])));
                    }
                }
            }
        }
        rows.sort_by_key(|r| (r.0, r.1));
        let mut s = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:9000\n@SQ\tSN:d\tLN:9000\n@RG\tID:g1\tSM:a\n@RG\tID:g2\tSM:a\n".to_string();
        for r in rows {
            s += &r.2;
            s.push('\n');
        }
        s + "u\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n"
    }

    /// SAMTOOLS_RS_MARKDUP_MEM changes nothing in what is written, whatever is asked for: the FNV-1a sums are of samtools
    /// 1.25's output followed by its statistics without their first line, the command.
    #[test]
    fn a_limit_changes_no_output() {
        let dir = std::env::temp_dir().join(format!("samtools-rs-markdup-mem-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let sam = deep();
        let st = dir.join("st");
        for (args, sum) in SUMS {
            let args: Vec<&str> = args.split_ascii_whitespace().chain(["-f", st.to_str().unwrap()]).collect();
            for mem in [None, Some("1"), Some("2000"), Some("60K")] {
                let out = run(&dir, &args, &sam, mem) + std::fs::read_to_string(&st).unwrap().split_once('\n').unwrap().1;
                let fnv = out.bytes().fold(14695981039346656037u64, |h, b| (h ^ b as u64).wrapping_mul(1099511628211));
                assert_eq!(fnv, sum, "{args:?} {mem:?}");
            }
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    const SUMS: [(&str, u64); 14] = [
        ("", 0xf4d241db634dc7f3),
        ("-r", 0xd40d19e4b37e34b9),
        ("-l 10 -t -d 70", 0x6a788656c502bd67),
        ("-S -t -d 100", 0x10759b4aea340d25),
        ("-d 2500 -S -r", 0x76ca049aba353cdb),
        ("-t --mode s", 0x2ea9d6ba04f5d6c7),
        ("--use-read-groups -d 70", 0xbb8575280750f257),
        ("--barcode-tag BC -t", 0xfa9afb6fc1230a07),
        ("--barcode-name -d 100 --move-umi-to-tag -t -S", 0xe507d3aa001987f5),
        ("--barcode-rgx :([ACGT]+)$ --duplicate-count", 0xe9cb46fc4f2d01f3),
        ("-c -t -d 70", 0xfb794de6ad8ea73e),
        ("--no-multi-dup -t -d 70 -S", 0x9467fbaef532477b),
        ("--include-fails -t", 0x4d6df835bb27d7ed),
        ("-d 7 -t --duplicate-count --read-coords ^(.*[:r])([0-9]*)([0-9])", 0xd1a44a2d4853b4d4),
    ];

    /// Past the limit, and only then, there is a temporary file: without a folder for it the run fails.
    #[test]
    fn a_limit_is_kept() {
        let dir = std::env::temp_dir().join(format!("samtools-rs-markdup-no-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (i, o) = (dir.join("i.sam"), dir.join("o.sam"));
        std::fs::write(&i, deep()).unwrap();
        let t = dir.join("none").join("t");
        let a: Vec<Vec<u8>> = ["markdup", "-T", t.to_str().unwrap(), i.to_str().unwrap(), o.to_str().unwrap()].map(|s| s.as_bytes().to_vec()).to_vec();
        for (mem, status) in [(None, 0), (Some("1G"), 0), (Some("10000"), 1), (Some("1"), 1)] {
            assert_eq!(markdup_with(&a, mem.map(|m| m.into())), status, "{mem:?}");
        }
        // reads that leave the window before the limit is reached need none, however many they are
        let far: String = (1..400).map(|i| format!("r{i}\t0\tc\t{}\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n", i * 1000)).collect();
        std::fs::write(&i, format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:500000\n{far}")).unwrap();
        assert_eq!(markdup_with(&a, Some("1000".into())), 0);
        // a value that is no size stops the run before its output is opened
        std::fs::remove_file(&o).unwrap();
        for mem in ["", "0", "x", "1T", "-1", "1 G", "1.5G", "64MB", "+5", "99999999999G", "99999999999999999999"] {
            assert_eq!(markdup_with(&a, Some(mem.into())), 1, "{mem:?}");
            assert!(!o.exists(), "{mem:?}");
        }
        std::fs::remove_dir_all(&dir).unwrap();
        for (mem, size) in [("7", 7), ("3k", 3 << 10), ("3K", 3 << 10), ("512M", 512 << 20), ("2g", 2 << 30)] {
            assert_eq!(mem_size(mem.as_ref()), Some(size));
        }
        // what a waiting read costs in memory with its record in the file
        assert_eq!(std::mem::size_of::<Entry>(), 96);
    }

    /// A filter that passes over the file's last reads: samtools 1.25 writes the last of them all the same, without
    /// its tags from BAM input to SAM (the expected lines are the C binary's). From BAM to BAM or CRAM, and with -S, the
    /// port leaves the read out (NOTES.md, Deliberate differences).
    #[test]
    fn filtered_reads_at_the_end() {
        let d = std::env::temp_dir().join(format!("samtools-rs-mdfilter-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let p = |n: &str| d.join(n).to_str().unwrap().to_string();
        let run = |main: fn(&[Vec<u8>]) -> i32, a: &[&str]| assert_eq!(main(&a.iter().map(|s| s.as_bytes().to_vec()).collect::<Vec<_>>()), 0, "{a:?}");
        let r = |n: &str, pos: u32, mq: u32, s: &str| format!("{n}\t0\tc\t{pos}\t{mq}\t4M\t*\t0\t0\t{s}\tIIII");
        let (hd, rg) = ("@HD\tVN:1.6\n@SQ\tSN:c\tLN:100\n@RG\tID:g\n", "\tRG:Z:g\n");
        let kept = format!("{}{rg}{}{rg}", r("r1", 1, 60, "ACGT"), r("r2", 41, 60, "TTTT"));
        let last = r("r3", 51, 5, "GGGG");
        std::fs::write(p("i.sam"), format!("{hd}{kept}{last}{rg}")).unwrap();
        run(crate::view::main, &["view", "--no-PG", "-b", "-o", &p("i.bam"), &p("i.sam")]);
        run(crate::view::main, &["view", "--no-PG", "-C", "--output-fmt-option", "no_ref=1", "-o", &p("i.cram"), &p("i.sam")]);
        for (i, o, extra, want) in [
            ("i.sam", "o.sam", "--no-PG", format!("{last}{rg}")),
            ("i.sam", "o.bam", "--no-PG", format!("{last}{rg}")),
            ("i.sam", "o.sam", "-S", format!("{last}{rg}")),
            ("i.cram", "o.sam", "--no-PG", format!("{last}{rg}")),
            ("i.cram", "o.bam", "--no-PG", format!("{last}{rg}")),
            ("i.bam", "o.sam", "--no-PG", format!("{last}\n")),
            ("i.bam", "o.bam", "--no-PG", String::new()),
            ("i.bam", "o.sam", "-S", String::new()),
        ] {
            run(super::markdup_main, &["markdup", extra, "--no-PG", "--input-fmt-option", "filter=mapq>20", &p(i), &p(o)]);
            run(crate::view::main, &["view", "--no-PG", "-o", &p("r.sam"), &p(o)]);
            assert_eq!(std::fs::read_to_string(p("r.sam")).unwrap(), format!("{kept}{want}"), "{i} {o} {extra}");
        }
        std::fs::remove_dir_all(&d).unwrap();
    }
}
