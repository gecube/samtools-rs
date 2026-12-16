//! samtools markdup (bam_markdup.c). The read buffer keeps klist's node pool (freed nodes reused last-in first-out),
//! so a duplicate chain that points at a read already written behaves as the C code's pointers do.

use std::collections::HashMap;
use std::io::Write;

use crate::alnout::{AlnOut, OutOpts, global_longs, parse_out_fmt, split_idx};
use crate::bam::{Header, Record, aux2i};
use crate::getopt::{GetoptError, HasArg::*, getopt_long, lo};
use crate::out::BgzfOut;
use crate::posixre::Re;
use crate::samin::AlnIn;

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

#[derive(Clone, Default)]
struct Entry {
    pair_key: Key,
    single_key: Key,
    b: Record,
    duplicate: Option<usize>,
    original: Option<usize>,
    dc: i32,
    pos: i64,
    dup_checked: bool,
    read_group: usize,
    /// sort-markdup's parallel runs: a read of the run's own part (written and counted), not of its halo or tail.
    own: bool,
}

/// klist with kmempool: node indices, freed nodes reused LIFO; a node's data stays as it was until reused.
struct KList {
    nodes: Vec<Entry>,
    next: Vec<Option<usize>>,
    free: Vec<usize>,
    head: usize,
    tail: usize,
}

impl KList {
    fn new() -> KList {
        let mut k = KList { nodes: Vec::new(), next: Vec::new(), free: Vec::new(), head: 0, tail: 0 };
        let h = k.alloc();
        k.head = h;
        k.tail = h;
        k
    }
    fn alloc(&mut self) -> usize {
        match self.free.pop() {
            Some(i) => i,
            None => {
                self.nodes.push(Entry::default());
                self.next.push(None);
                self.nodes.len() - 1
            }
        }
    }
    /// kl_pushp: the old tail's slot, a new sentinel behind it.
    fn pushp(&mut self) -> usize {
        let p = self.alloc();
        self.next[p] = None;
        let q = self.tail;
        self.next[q] = Some(p);
        self.tail = p;
        q
    }
    fn shift(&mut self) {
        if self.next[self.head].is_none() {
            return;
        }
        let p = self.head;
        self.head = self.next[p].unwrap();
        self.free.push(p);
    }
}

#[derive(Clone, Copy, Default)]
pub struct Stats {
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

impl Stats {
    pub fn add(&mut self, o: &Stats) {
        self.reading += o.reading;
        self.writing += o.writing;
        self.excluded += o.excluded;
        self.duplicate += o.duplicate;
        self.single += o.single;
        self.pair += o.pair;
        self.single_dup += o.single_dup;
        self.examined += o.examined;
        self.optical += o.optical;
        self.single_optical += o.single_optical;
        self.np_duplicate += o.np_duplicate;
        self.np_opt_duplicate += o.np_opt_duplicate;
    }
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

struct State<'a> {
    p: &'a Param,
    kl: KList,
    pair_hash: KeyMap<usize>,
    single_hash: KeyMap<usize>,
    dup_hash: HashMap<Vec<u8>, DupMap>,
    stats: Vec<Stats>,
    warn_bc: i64,
    warn_opt: i64,
}

impl State<'_> {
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
        let mut cur = self.kl.nodes[ori].duplicate;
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
                c.score = calc_score(&self.kl.nodes[cn].b);
                if current_paired {
                    c.mate_score = get_mate_score(&self.kl.nodes[cn].b);
                    if c.mate_score == -1 {
                        eprintln!("samtools markdup: error, no ms score tag. Please run samtools fixmate on file first.\n");
                        ret = -1;
                        break;
                    }
                }
            }
            cur = self.kl.nodes[cn].duplicate;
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
        while let Some(o) = self.kl.nodes[n].original {
            n = o;
        }
        let rg = self.kl.nodes[n].read_group;
        let r = self.check_chain_against_original(n, list, rg);
        if r != 0 {
            if r < 0 {
                return Err(());
            }
            return Ok(());
        }
        if self.p.opt_dist != 0 {
            self.check_duplicate_chain(list, rg)?;
        }
        Ok(())
    }

    fn test_for_duplication(&mut self, node: usize) -> Result<(), ()> {
        let p = self.p;
        let rg = self.kl.nodes[node].read_group;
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
            self.kl.nodes[node].pos = single_key.this_coord;
            let sk = hkey(&single_key);
            match self.single_hash.get(&sk).copied() {
                None => {
                    self.single_hash.insert(sk, node);
                    self.kl.nodes[node].single_key = single_key;
                }
                Some(bp) => {
                    if !has_mate(&self.kl.nodes[bp].b) {
                        let dup = bp;
                        if p.check_chain {
                            self.kl.nodes[node].duplicate = Some(bp);
                            self.kl.nodes[bp].original = Some(node);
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
                    self.kl.nodes[node].pair_key = pair_key;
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
                        old_score = calc_score(ob) + m;
                        let m = get_mate_score(nb);
                        if m == -1 {
                            eprintln!("samtools markdup: error, no ms score tag. Please run samtools fixmate on file first.\n");
                            return Err(());
                        }
                        new_score = calc_score(nb) + m;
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
                            match self.kl.nodes[node].duplicate {
                                Some(mut c) => {
                                    while let Some(d) = self.kl.nodes[c].duplicate {
                                        c = d;
                                    }
                                    self.kl.nodes[c].duplicate = Some(bp);
                                }
                                None => self.kl.nodes[node].duplicate = Some(bp),
                            }
                            self.kl.nodes[bp].original = Some(node);
                        }
                        self.pair_hash.insert(hkey(&pair_key), node);
                        orig = node;
                    } else {
                        if p.check_chain {
                            if let Some(bd) = self.kl.nodes[bp].duplicate {
                                if let Some(nd) = self.kl.nodes[node].duplicate {
                                    let mut c = bd;
                                    while let Some(d) = self.kl.nodes[c].duplicate {
                                        c = d;
                                    }
                                    self.kl.nodes[c].duplicate = Some(nd);
                                }
                                self.kl.nodes[node].duplicate = Some(bd);
                            }
                            self.kl.nodes[bp].duplicate = Some(node);
                            self.kl.nodes[node].original = Some(bp);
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
            self.kl.nodes[node].pos = single_key.this_coord;
            let sk = hkey(&single_key);
            match self.single_hash.get(&sk).copied() {
                None => {
                    self.single_hash.insert(sk, node);
                    self.kl.nodes[node].single_key = single_key;
                }
                Some(bp) => {
                    if has_mate(&self.kl.nodes[bp].b) {
                        if p.check_chain {
                            if let Some(bd) = self.kl.nodes[bp].duplicate {
                                self.kl.nodes[node].duplicate = Some(bd);
                            }
                            self.kl.nodes[bp].duplicate = Some(node);
                            self.kl.nodes[node].original = Some(bp);
                        }
                        self.kl.nodes[bp].dc += 1;
                        self.mark_duplicates(bp, node, rg, false)?;
                    } else {
                        let old_score = calc_score(&self.kl.nodes[bp].b);
                        let new_score = calc_score(&self.kl.nodes[node].b);
                        let (dup, orig);
                        if new_score > old_score {
                            dup = bp;
                            let bdc = self.kl.nodes[bp].dc;
                            self.kl.nodes[node].dc += bdc;
                            if p.check_chain {
                                self.kl.nodes[node].duplicate = Some(bp);
                                self.kl.nodes[bp].original = Some(node);
                            }
                            self.single_hash.insert(hkey(&single_key), node);
                            orig = node;
                        } else {
                            if p.check_chain {
                                if let Some(bd) = self.kl.nodes[bp].duplicate {
                                    self.kl.nodes[node].duplicate = Some(bd);
                                }
                                self.kl.nodes[bp].duplicate = Some(node);
                                self.kl.nodes[node].original = Some(bp);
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

struct Tmp {
    path: String,
    out: Option<BgzfOut>,
    buf: Vec<u8>,
}

fn usage() -> i32 {
    eprint!("\nUsage:  samtools markdup <input.bam> <output.bam>\n\n");
    1
}

/// Where markdup reads its records: a file (AlnIn) or, for sort-markdup, sort's output handed over in memory.
pub trait MdIn {
    fn read_header(&mut self) -> Result<Header, ()>;
    fn read(&mut self, h: &Header, b: &mut Record) -> Result<bool, crate::bam::ReadErr>;
    /// sort-markdup's parallel form: sort's input partitioned by genomic bucket, when sort made it (else the
    /// records come through read()).
    fn take_part(&mut self) -> Option<Box<crate::sortmd::Part>> {
        None
    }
    /// Threads the output's compression may use besides -@ (sort-markdup's parallel form: sort's -@).
    fn extra_threads(&self) -> usize {
        0
    }
}

impl MdIn for AlnIn {
    fn read_header(&mut self) -> Result<Header, ()> {
        AlnIn::read_header(self)
    }
    #[inline]
    fn read(&mut self, h: &Header, b: &mut Record) -> Result<bool, crate::bam::ReadErr> {
        AlnIn::read(self, h, b)
    }
}

/// markdup's output: AlnOut, or for sort-markdup a BAM writer that builds the index as it writes.
pub trait MdOut {
    fn header(&mut self, h: &Header) -> Result<(), ()>;
    fn write(&mut self, h: &Header, b: &Record) -> Result<(), ()>;
    fn is_bgzf(&self) -> bool {
        true
    }
    /// The BAM writer of sort-markdup, which takes records already encoded (write_raw).
    fn raw(&mut self) -> Option<&mut crate::sortmd::IdxBamOut> {
        None
    }
}

impl MdOut for AlnOut {
    fn header(&mut self, h: &Header) -> Result<(), ()> {
        AlnOut::header(self, h)
    }
    #[inline]
    fn write(&mut self, h: &Header, b: &Record) -> Result<(), ()> {
        AlnOut::write(self, h, b)
    }
}

enum AnyOut {
    Aln(AlnOut),
    Idx(crate::sortmd::IdxBamOut),
}

impl MdOut for AnyOut {
    fn is_bgzf(&self) -> bool {
        match self {
            AnyOut::Aln(o) => o.is_bgzf(),
            AnyOut::Idx(_) => true,
        }
    }
    fn header(&mut self, h: &Header) -> Result<(), ()> {
        match self {
            AnyOut::Aln(o) => o.header(h),
            AnyOut::Idx(o) => o.header(h),
        }
    }
    #[inline]
    fn write(&mut self, h: &Header, b: &Record) -> Result<(), ()> {
        match self {
            AnyOut::Aln(o) => o.write(h, b),
            AnyOut::Idx(o) => o.write(b),
        }
    }
    fn raw(&mut self) -> Option<&mut crate::sortmd::IdxBamOut> {
        match self {
            AnyOut::Idx(o) => Some(o),
            AnyOut::Aln(_) => None,
        }
    }
}

/// One job's markdup in sort-markdup's parallel form: its records encoded as written, their index entries
/// (tid, beg, end, mapped, length), and what it adds to the stats.
pub struct RangeOut {
    pub bam: Vec<u8>,
    pub idx: Vec<(i32, i64, i64, bool, u32)>,
    pub stats: Vec<Stats>,
    pub warn_bc: i64,
    pub warn_opt: i64,
}

/// markdup's settings for runs over parts of the input (sort-markdup's parallel form).
pub struct ParMd<'a> {
    p: &'a Param,
    rg_ids: &'a HashMap<Vec<u8>, usize>,
    num_groups: usize,
}

// SAFETY: par_ok() admits no regex (Param's only non-Sync parts, rgx and bc_rgx, are None), and nothing else in
// Param is mutated or shared mutably.
unsafe impl Sync for ParMd<'_> {}
unsafe impl Send for ParMd<'_> {}

/// Whether a duplicate decision can be made from the reads around it alone: no -S (a supplementary's mate state goes
/// through a file to the end), no -t/-d (chains of optical checks), no barcodes (warnings printed in read order).
fn par_ok(p: &Param) -> bool {
    !p.supp && !p.tag && p.opt_dist == 0 && p.barcode.is_none() && p.bc_rgx.is_none() && p.rgx.is_none() && !p.check_chain && !p.move_umi
}

/// The farthest a read's duplicate-key coordinates (unclipped start or end) and markdup's scope position are from its
/// POS (0-based); reads whose keys can be equal are at most twice this apart.
pub fn key_reach(b: &Record) -> i64 {
    if b.n_cigar == 0 {
        return 2;
    }
    let s = (unclipped_start(b) - b.pos).abs();
    let e = (unclipped_end(b) - b.pos).abs();
    s.max(e) + 1
}

impl ParMd<'_> {
    pub fn num_stats(&self) -> usize {
        self.num_groups + 1
    }

    /// markdup over `recs` (sorted, each with whether it is the job's own), as the whole stream's run would decide
    /// for the own reads: the reads before them (halo) and after (tail) are run too, but only own reads are written
    /// and counted. With `flush`, the output so far is handed to it whenever it passes 1 MiB (stats come at the end).
    pub fn run(
        &self,
        recs: impl Iterator<Item = (Record, bool)>,
        mut out: RangeOut,
        mut flush: Option<&mut dyn FnMut(&mut RangeOut) -> Result<(), ()>>,
    ) -> Result<RangeOut, ()> {
        let p = self.p;
        let mut st = State {
            p,
            kl: KList::new(),
            pair_hash: KeyMap::default(),
            single_hash: KeyMap::default(),
            dup_hash: HashMap::new(),
            stats: vec![Stats::default(); self.num_groups + 1],
            warn_bc: 0,
            warn_opt: 0,
        };
        out.bam.clear();
        out.idx.clear();
        let mut saved = st.stats.clone();
        let mut in_read = st.kl.pushp();
        let mut prev_tid: i32;
        let mut prev_coord: i64;
        let exclude: u16 = FSECONDARY | FSUPP | FUNMAP | if p.include_fails { 0 } else { FQCFAIL };
        let write_rec = |st: &mut State, node: usize, out: &mut RangeOut| -> Result<(), ()> {
            let rg = st.kl.nodes[node].read_group;
            if p.dc && st.kl.nodes[node].b.flag & FDUP == 0 {
                let dc = st.kl.nodes[node].dc as i64;
                let _ = st.kl.nodes[node].b.aux_update_int(*b"dc", dc);
            }
            let b = &st.kl.nodes[node].b;
            let at = out.bam.len();
            if b.write_bam(&mut out.bam).is_err() {
                eprintln!("samtools markdup: error, writing output failed on final write.\n");
                return Err(());
            }
            out.idx.push((b.tid, b.pos, b.endpos(), b.flag & FUNMAP == 0, (out.bam.len() - at) as u32));
            st.stats[rg].writing += 1;
            Ok(())
        };
        for (rec, own_read) in recs {
            st.kl.nodes[in_read].b = rec;
            let (tid, pos) = (st.kl.nodes[in_read].b.tid, st.kl.nodes[in_read].b.pos);
            prev_coord = pos;
            prev_tid = tid;
            {
                let e = &mut st.kl.nodes[in_read];
                e.pos = pos;
                e.pair_key.single = 1;
                e.single_key.single = 0;
                e.duplicate = None;
                e.original = None;
                e.dup_checked = false;
                e.read_group = 0;
                e.dc = 1;
                e.own = own_read;
            }
            if p.read_groups
                && let Some(s) = st.kl.nodes[in_read].b.aux_find(*b"RG")
                && let Some(rg) = st.kl.nodes[in_read].b.aux_z(s)
                && let Some(&g) = self.rg_ids.get(rg)
            {
                st.kl.nodes[in_read].read_group = g;
            }
            let rg = st.kl.nodes[in_read].read_group;
            if own_read {
                st.stats[rg].reading += 1;
            }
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
            if st.kl.nodes[in_read].b.flag & exclude == 0 {
                if own_read {
                    st.stats[rg].examined += 1;
                    st.test_for_duplication(in_read)?;
                } else {
                    saved.copy_from_slice(&st.stats);
                    let (wb, wo) = (st.warn_bc, st.warn_opt);
                    let r = st.test_for_duplication(in_read);
                    st.stats.copy_from_slice(&saved);
                    (st.warn_bc, st.warn_opt) = (wb, wo);
                    r?;
                }
            } else if own_read {
                st.stats[rg].excluded += 1;
            }
            loop {
                let rq = st.kl.head;
                if rq == st.kl.tail {
                    break;
                }
                let e = &st.kl.nodes[rq];
                if e.pos + p.max_length as i64 > prev_coord && e.b.tid == prev_tid && (prev_tid != -1 || prev_coord != -1) {
                    break;
                }
                if st.kl.nodes[rq].own && (!p.remove_dups || st.kl.nodes[rq].b.flag & FDUP == 0) {
                    write_rec(&mut st, rq, &mut out)?;
                }
                if st.kl.nodes[rq].pair_key.single == 0 {
                    let k = hkey(&st.kl.nodes[rq].pair_key);
                    st.pair_hash.remove(&k);
                }
                if st.kl.nodes[rq].single_key.single == 1 {
                    let k = hkey(&st.kl.nodes[rq].single_key);
                    st.single_hash.remove(&k);
                }
                st.kl.shift();
            }
            if let Some(f) = flush.as_mut()
                && out.bam.len() >= 1 << 20
            {
                f(&mut out)?;
            }
            in_read = st.kl.pushp();
            st.kl.nodes[in_read].b = Record::default();
            st.kl.nodes[in_read].own = false;
        }
        loop {
            let rq = st.kl.head;
            if rq == st.kl.tail {
                break;
            }
            if st.kl.nodes[rq].own && (!p.remove_dups || st.kl.nodes[rq].b.flag & FDUP == 0) {
                write_rec(&mut st, rq, &mut out)?;
            }
            st.kl.shift();
        }
        out.stats = st.stats;
        out.warn_bc = st.warn_bc;
        out.warn_opt = st.warn_opt;
        Ok(out)
    }
}

pub fn markdup_main(args: &[Vec<u8>]) -> i32 {
    markdup_run::<AlnIn>(args, crate::arg_list(), None)
}

/// samtools markdup with `args` (args[0] is "markdup"), `cl` as its command line (@PG CL, the stats' COMMAND);
/// `fused` replaces the input file (whose name is then not opened) and makes a BAM output index itself as written.
fn md_longs() -> Vec<crate::getopt::LongOpt> {
    let mut longs = global_longs(b'@' as i32, b'O' as i32);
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
    longs
}

/// markdup's -@ in `args` (0 when not given or the options do not parse), for sort-markdup.
pub fn md_threads(args: &[Vec<u8>]) -> usize {
    let Ok(p) = getopt_long(args, "rsl:StT:O:@:f:d:cm:u", &md_longs()) else { return 0 };
    let mut t = 0;
    for (c, a) in p.opts {
        if c == b'@' as i32 {
            t = a.and_then(|a| crate::getopt::parse_int(&a)).map(|v| v.max(0) as usize).unwrap_or(0);
        }
    }
    t
}

pub fn markdup_run<I: MdIn>(args: &[Vec<u8>], cl: Vec<u8>, fused: Option<I>) -> i32 {
    let longs = md_longs();
    let p = match getopt_long(args, "rsl:StT:O:@:f:d:cm:u", &longs) {
        Ok(p) => p,
        Err(GetoptError::Unknown(..)) | Err(GetoptError::MissingArg) => return usage(),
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
        arg_list: cl,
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
    };
    let mut tmpprefix = String::new();
    let mut uncompressed = false;
    let mut regex: Option<Vec<u8>> = None;
    let mut bc_regex: Option<Vec<u8>> = None;
    let mut regex_order: Vec<u8> = b"txy".to_vec();
    let mut bc_name = false;
    let mut out_fmt: Option<bool> = None;
    let mut oo = OutOpts::default();
    let mut nthreads = 0usize;
    let mut reference: Option<String> = None;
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
                match parse_out_fmt(&a) {
                    Some(f) => out_fmt = Some(f),
                    None => {
                        eprintln!("samtools markdup: output format not supported by this port");
                        return 1;
                    }
                }
            }
            2004 if oo.output_fmt_option(&a).is_err() => return usage(),
            2002 | 2005 => {
                if let Some(r) = crate::alnout::in_reference(c, &a) {
                    reference = Some(r);
                }
            }
            2008 if !crate::hts::parse_verbosity(&a) => return usage(),
            2001 | 2004 | 2008 => {}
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
    let fn_in = s(&p.operands[0]);
    let fn_out = s(&p.operands[1]);
    let is_fused = fused.is_some();
    let extra = fused.as_ref().map(|f| f.extra_threads()).unwrap_or(0);
    let mut rd: Result<I, AlnIn> = match fused {
        Some(f) => Ok(f),
        None => match AlnIn::open_ref(&fn_in, nthreads, reference.as_deref()) {
            Ok(mut r) => {
                if nthreads > 0 {
                    r.set_cram_threads(nthreads, crate::cram::qsize_pool(nthreads));
                }
                Err(r)
            }
            Err(_) => {
                eprintln!("samtools markdup: error, failed to open \"{fn_in}\" for input: No such file or directory");
                return 1;
            }
        },
    };
    // wmode "w"[0]"b", the last letter replaced by the extension's: .sam gives SAM, anything else BAM.
    let ext = crate::alnout::ext_is_bam(&fn_out);
    let bam = out_fmt.unwrap_or(ext != Some(false));
    let level = if uncompressed { Some(0) } else { None };
    // sort-markdup: BAM written with its BAI built on the fly (CSI goes the usual way, from the file afterwards).
    let fused_bai = is_fused && bam && {
        let (_, idx) = split_idx(&fn_out);
        !param.write_index || idx.is_some_and(|i| i.ends_with(".bai"))
    };
    let opened = if fused_bai {
        let (file, idx) = split_idx(&fn_out);
        crate::sortmd::IdxBamOut::open(file, oo.level(level), nthreads + extra, param.write_index.then(|| idx.unwrap().to_string())).map(AnyOut::Idx)
    } else {
        AlnOut::open_opts(&fn_out, bam, level, nthreads, &oo).map(AnyOut::Aln)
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
    let mut ret = match &mut rd {
        Ok(f) => mark_duplicates(&mut param, f, &mut out, nthreads),
        Err(a) => mark_duplicates(&mut param, a, &mut out, nthreads),
    };
    let indexed = matches!(out, AnyOut::Idx(_));
    let closed = match out {
        AnyOut::Aln(o) => o.close(),
        AnyOut::Idx(o) => o.close(ret == 0),
    };
    if closed.is_err() {
        eprintln!("samtools markdup: error closing output file.\n");
        ret = 1;
    }
    // sam_idx_save at the end of bam_mark_duplicates: the index of the written file.
    if ret == 0 && param.write_index && !indexed {
        if let Some(idx) = crate::alnout::auto_index(&fn_out, true) {
            if crate::alnout::save_index("markdup: error, writing index failed", &fn_out, &idx, nthreads).is_err() {
                return 1;
            }
        }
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

fn mark_duplicates<I: MdIn, O: MdOut>(param: &mut Param, rd: &mut I, out: &mut O, _threads: usize) -> i32 {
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
    if out.header(&h).is_err() {
        eprintln!("samtools markdup: error writing header.\n");
        return 1;
    }
    if param.write_index && crate::alnout::auto_index(&param.out_fn, out.is_bgzf()).is_none() {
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
    if par_ok(param) && out.raw().is_some()
        && let Some(part) = rd.take_part()
    {
        let pm = ParMd { p: param, rg_ids: &rg_ids, num_groups };
        let o = out.raw().unwrap();
        let (r, stats, warn_bc, warn_opt) = crate::sortmd::run_parallel(*part, &pm, o, _threads);
        if r.is_err() {
            return 1;
        }
        report(param, &stats, num_groups, &rg_names, warn_bc, warn_opt);
        return 0;
    }
    let p: &Param = param;
    let mut st = State {
        p,
        kl: KList::new(),
        pair_hash: KeyMap::default(),
        single_hash: KeyMap::default(),
        dup_hash: HashMap::new(),
        stats: vec![Stats::default(); num_groups + 1],
        warn_bc: 0,
        warn_opt: 0,
    };
    let mut in_read = st.kl.pushp();
    let mut tmp: Option<Tmp> = None;
    if p.supp {
        let mut count = 0;
        loop {
            let name = format!("{}.{}", p.prefix, count);
            match std::fs::OpenOptions::new().write(true).read(true).create_new(true).open(&name) {
                Ok(f) => {
                    let w: Box<dyn Write + Send> = Box::new(std::io::BufWriter::with_capacity(1 << 16, f));
                    tmp = Some(Tmp { path: name, out: Some(BgzfOut::new(w, Some(1), 0)), buf: Vec::new() });
                    break;
                }
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists && count < 100000 => count += 1,
                Err(_) => {
                    eprintln!("[tmp_file] Error: unable to create tmp file {name}.");
                    eprintln!("samtools markdup: error, unable to open tmp file {}.\n", p.prefix);
                    return 1;
                }
            }
        }
    }
    let pchain = p.check_chain;
    let mut prev_tid: i32 = 0;
    let mut prev_coord: i64 = 0;
    let mut dup_list: Vec<Check> = Vec::new();
    let mut exclude: u16 = 0;
    let fail = |tmp: &Option<Tmp>| {
        if let Some(t) = tmp {
            let _ = std::fs::remove_file(&t.path);
        }
        1
    };
    let write_rec = |st: &mut State, node: usize, tmp: &mut Option<Tmp>, out: &mut O, h: &Header| -> Result<(), ()> {
        let p = st.p;
        let rg = st.kl.nodes[node].read_group;
        if p.dc && st.kl.nodes[node].b.flag & FDUP == 0 {
            let dc = st.kl.nodes[node].dc as i64;
            let _ = st.kl.nodes[node].b.aux_update_int(*b"dc", dc);
        }
        if p.move_umi {
            move_umi_to_tag(p, &mut st.kl.nodes[node].b)?;
        }
        if let Some(t) = tmp.as_mut() {
            st.kl.nodes[node].b.write_bam(&mut t.buf)?;
            if t.buf.len() >= 1 << 16 {
                let r = t.out.as_mut().unwrap().write_bam_records(&t.buf);
                t.buf.clear();
                r.map_err(|_| eprintln!("samtools markdup: error, writing temp output failed on final write.\n"))?;
            }
        } else if out.write(h, &st.kl.nodes[node].b).is_err() {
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
                return fail(&tmp);
            }
        }
        let (tid, pos) = (st.kl.nodes[in_read].b.tid, st.kl.nodes[in_read].b.pos);
        if tid >= 0 && (tid < prev_tid || (tid == prev_tid && pos < prev_coord)) {
            eprintln!("samtools markdup: error, not in coordinate sorted order.\n");
            return fail(&tmp);
        }
        prev_coord = pos;
        prev_tid = tid;
        {
            let e = &mut st.kl.nodes[in_read];
            e.pos = pos;
            e.pair_key.single = 1;
            e.single_key.single = 0;
            e.duplicate = None;
            e.original = None;
            e.dup_checked = false;
            e.read_group = 0;
            e.dc = 1;
        }
        if p.read_groups
            && let Some(s) = st.kl.nodes[in_read].b.aux_find(*b"RG")
            && let Some(rg) = st.kl.nodes[in_read].b.aux_z(s)
            && let Some(&g) = rg_ids.get(rg)
        {
            st.kl.nodes[in_read].read_group = g;
        }
        let rg = st.kl.nodes[in_read].read_group;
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
                return fail(&tmp);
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
            if e.pos + p.max_length as i64 > prev_coord && e.b.tid == prev_tid && (prev_tid != -1 || prev_coord != -1) {
                break;
            }
            if st_chain(&mut st, rq, &mut dup_list).is_err() {
                return fail(&tmp);
            }
            if (!p.remove_dups || st.kl.nodes[rq].b.flag & FDUP == 0) && write_rec(&mut st, rq, &mut tmp, out, &h).is_err() {
                return fail(&tmp);
            }
            if st.kl.nodes[rq].pair_key.single == 0 {
                let k = hkey(&st.kl.nodes[rq].pair_key);
                st.pair_hash.remove(&k);
            }
            if st.kl.nodes[rq].single_key.single == 1 {
                let k = hkey(&st.kl.nodes[rq].single_key);
                st.single_hash.remove(&k);
            }
            st.kl.shift();
        }
        in_read = st.kl.pushp();
        st.kl.nodes[in_read].b = Record::default();
    }
    // write_out_end_of_list: the last slot is a fresh, empty record.
    loop {
        let rq = st.kl.head;
        if rq == st.kl.tail {
            break;
        }
        if !st.kl.nodes[rq].b.data.is_empty() {
            if st_chain(&mut st, rq, &mut dup_list).is_err() {
                return fail(&tmp);
            }
            if (!p.remove_dups || st.kl.nodes[rq].b.flag & FDUP == 0) && write_rec(&mut st, rq, &mut tmp, out, &h).is_err() {
                return fail(&tmp);
            }
        }
        st.kl.shift();
    }
    if let Some(mut t) = tmp.take() {
        let mut o = t.out.take().unwrap();
        if o.write_bam_records(&t.buf).is_err() || o.finish().is_err() {
            eprintln!("samtools markdup: error, unable to end tmp writing.\n");
            return fail(&Some(t));
        }
        let src = match crate::hts::open_src(&t.path) {
            Ok(s) => s,
            Err(_) => return fail(&Some(t)),
        };
        let _ = std::fs::remove_file(&t.path);
        let mut r = crate::hts::Bgzf::new(src, 0);
        let mut b = Record::default();
        loop {
            match b.read(&mut r) {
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
                if out.write(&h, &b).is_err() {
                    eprintln!("samtools markdup: error, writing final output failed.\n");
                    return 1;
                }
            }
        }
    }
    report(p, &st.stats, num_groups, &rg_names, st.warn_bc, st.warn_opt);
    0
}

/// The warning counts and the stats (-s, -f, --json) at the end of bam_mark_duplicates.
fn report(p: &Param, stats: &[Stats], num_groups: usize, rg_names: &[Vec<u8>], warn_bc: i64, warn_opt: i64) {
    if warn_opt != 0 {
        eprintln!("samtools markdup: warning, number of failed attempts to get coordinates from read names = {}\n", warn_opt);
    }
    if warn_bc != 0 {
        eprintln!("samtools markdup: warning, number of failed attempts to get barcodes = {}\n", warn_bc);
    }
    if p.do_stats {
        let mut text = Vec::new();
        let mut total = stats[0];
        if p.read_groups {
            for s in &stats[1..=num_groups] {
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
                if stats[0].reading != 0 {
                    write_stats(&mut text, Some(("READ GROUP: ", b"ungrouped")), &stats[0]);
                    text.push(b'\n');
                }
                for i in 0..num_groups {
                    write_stats(&mut text, Some(("READ GROUP: ", &rg_names[i])), &stats[i + 1]);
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
                if stats[0].reading != 0 {
                    text.extend_from_slice(format!("{s8}{{\n").as_bytes());
                    write_json_stats(&mut text, s12, Some(b"ungrouped"), &stats[0], "\n");
                    text.extend_from_slice(format!("{s8}}},\n").as_bytes());
                }
                for i in 0..num_groups {
                    text.extend_from_slice(format!("{s8}{{\n").as_bytes());
                    write_json_stats(&mut text, s12, Some(&rg_names[i]), &stats[i + 1], "\n");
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
}
