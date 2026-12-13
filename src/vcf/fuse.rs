//! `bcftools mpileup-call <mpileup args> -- <call args>` (port-only): `bcftools mpileup ... -Ou | bcftools call ...`
//! in one process. mpileup runs on the main thread and hands its records to call (on a second thread) in memory
//! instead of through BCF bytes; call then runs exactly as it does on a stream. The output, stderr messages and exit
//! status are those of the pipe (the status: mpileup's when it fails, else call's).
//!
//! The handoff is the Record itself: the BCF writer and reader only copy rid, pos, rlen, qual, the four counts and
//! the shared/indiv bytes of a packed record (mpileup's records are packed), so the receiving side takes exactly
//! those fields; the header goes over as the text the BCF header block carries, parsed as bcf_hdr_read does.
//!
//! SAMTOOLS_RS_ACCEL=gvcf adds a fast path for `call --gvcf` (see snp_site): at a SNP site that is certain to end
//! in a reference gVCF block, mpileup does not build the record and call does not run its per-record work; the
//! block logic gets the values it reads of such a record (gvcf.rs ref_site).

use super::b2b::{B2B_INFO_RPBZ, B2B_INFO_SCBZ, B2B_INFO_VDB, CallAux, get_position};
use super::baq::{SEQ_NT16_INT, qat, seqi};
use super::hdr::Header;
use super::plp::{Node, Pileup1};
use crate::bam::BAM_FUNMAP;
use super::rec::Record;
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};

/// call's run() found no input: mpileup stopped before writing its header (the pipe's call would fail reading an
/// empty stream; the status is mpileup's).
pub const NO_INPUT: i32 = -1000;

const BATCH: usize = 2048;

/// What call needs of a SNP site the fast path takes: position, REF and, per sample, FORMAT/DP and whether the
/// sample's PLs are all 0 (mcall then calls its genotype missing).
#[derive(Default)]
pub struct RefSite {
    pub rid: i32,
    pub pos: i64,
    pub refa: u8,
    pub dp: Vec<i32>,
    pub pl0: Vec<bool>,
}

/// The fast path's view of call's settings (sent by call once it has set up).
#[derive(Clone)]
pub struct FastCfg {
    /// -V snps: call drops every SNP record before anything else.
    pub drop_snps: bool,
    /// The default (no -M): call drops a record whose REF starts with N.
    pub acgt_only: bool,
    /// --gvcf's DP ranges.
    pub gvcf: Option<Vec<i32>>,
}

enum Entry {
    Rec(Record),
    Ref { rid: i32, pos: i64, refa: u8, off: usize },
}

#[derive(Default)]
struct Batch {
    items: Vec<Entry>,
    /// per Ref entry: nsmpl DP values, then nsmpl all-zero-PL flags (0/1)
    vals: Vec<i32>,
}

enum Msg {
    Header(Header),
    Batch(Batch),
}

/// call's side of the link: the header, then batches of records and REF sites.
pub struct CallLink {
    rx: Receiver<Msg>,
    ready: SyncSender<Option<FastCfg>>,
    got_header: bool,
}

impl CallLink {
    /// The input's header (None when mpileup ended without one).
    pub fn open(&mut self) -> Option<FusedIn> {
        loop {
            match self.rx.recv() {
                Ok(Msg::Header(h)) => {
                    self.got_header = true;
                    // the records follow on the same channel: FusedIn takes it over
                    let (tx, rx) = sync_channel(0);
                    drop(tx);
                    let rx = std::mem::replace(&mut self.rx, rx);
                    return Some(FusedIn { header: h, rx, batch: Batch::default(), i: 0, site: RefSite::default() });
                }
                Ok(Msg::Batch(_)) => continue,
                Err(_) => return None,
            }
        }
    }

    /// call has set up (header written): whether, and how, mpileup may take the gVCF fast path.
    pub fn ready(&mut self, cfg: Option<FastCfg>) {
        let fast = cfg.filter(|_| crate::accel::init() & crate::accel::GVCF != 0);
        let _ = self.ready.send(fast);
    }
}

/// call's input from the link.
pub struct FusedIn {
    pub header: Header,
    rx: Receiver<Msg>,
    batch: Batch,
    i: usize,
    site: RefSite,
}

impl FusedIn {
    /// The next record (copied into `rec`, whose buffers call reuses), a REF site (see site()), or the end.
    pub fn next(&mut self, rec: &mut Record) -> super::call::Next {
        use super::call::Next;
        loop {
            if self.i < self.batch.items.len() {
                let i = self.i;
                self.i += 1;
                match &self.batch.items[i] {
                    Entry::Rec(r) => {
                        // what bcf_read1 fills of a record
                        rec.rid = r.rid;
                        rec.pos = r.pos;
                        rec.rlen = r.rlen;
                        rec.qual = r.qual;
                        rec.n_info = r.n_info;
                        rec.n_allele = r.n_allele;
                        rec.n_sample = r.n_sample;
                        rec.n_fmt = r.n_fmt;
                        rec.errcode = 0;
                        rec.is_64bit = false;
                        rec.unpacked = false;
                        rec.shared.clear();
                        rec.shared.extend_from_slice(&r.shared);
                        rec.indiv.clear();
                        rec.indiv.extend_from_slice(&r.indiv);
                        return Next::Rec;
                    }
                    &Entry::Ref { rid, pos, refa, off } => {
                        let n = self.header.n_samples();
                        let s = &mut self.site;
                        s.rid = rid;
                        s.pos = pos;
                        s.refa = refa;
                        s.dp.clear();
                        s.dp.extend_from_slice(&self.batch.vals[off..off + n]);
                        s.pl0.clear();
                        s.pl0.extend(self.batch.vals[off + n..off + 2 * n].iter().map(|&v| v != 0));
                        return Next::Ref;
                    }
                }
            }
            match self.rx.recv() {
                Ok(Msg::Batch(b)) => {
                    self.batch = b;
                    self.i = 0;
                }
                Ok(Msg::Header(_)) => continue,
                Err(_) => return Next::Eof,
            }
        }
    }

    /// The REF site Next::Ref announced.
    pub fn site(&self) -> &RefSite {
        &self.site
    }
}

/// mpileup's output: a BCF/VCF writer (bcftools mpileup) or, for mpileup-call, call on its own thread.
pub trait MpOut {
    /// mpileup's header is complete: Err(status) stops mpileup.
    fn header(&mut self, vh: &Header) -> Result<(), i32>;
    fn record(&mut self, rec: Record);
    /// A SNP site before bcf_call_glfgen (the samples' pileups, the reference base as nt16): true when the fast
    /// path took it (no glfgen, combine or record; the indel part of the position runs as usual).
    fn snp_site(&mut self, site: SnpSite) -> bool;
}

/// What the fast path reads of a SNP site.
pub struct SnpSite<'a> {
    pub plp: &'a [Vec<Pileup1>],
    pub nodes: &'a [Node],
    pub ref16: i32,
    pub bca: &'a CallAux,
    pub tid: i32,
    pub pos: i64,
}

/// The mpileup side of mpileup-call.
struct Sink {
    tx: Option<SyncSender<Msg>>,
    ready: Receiver<Option<FastCfg>>,
    batch: Batch,
    fast: Option<FastCfg>,
    nsmpl: usize,
    /// sites the fast path took (stderr summary with SAMTOOLS_RS_ACCEL_STATS)
    n_fast: u64,
    n_snp: u64,
    scratch: Vec<Vec<u8>>,
}

impl Sink {
    fn flush(&mut self) {
        if self.batch.items.is_empty() {
            return;
        }
        let b = std::mem::take(&mut self.batch);
        if let Some(tx) = &self.tx {
            // a closed channel: call has stopped (it exits the process itself on an error)
            let _ = tx.send(Msg::Batch(b));
        }
    }
}

impl MpOut for Sink {
    fn header(&mut self, vh: &Header) -> Result<(), i32> {
        // the header as call reads it from the BCF stream: the BCF header text (with IDX) parsed again
        let txt = vh.format(true);
        let Some(h) = Header::parse(&txt) else { return Err(255) };
        self.nsmpl = h.n_samples();
        if let Some(tx) = &self.tx {
            if tx.send(Msg::Header(h)).is_err() {
                return Ok(());
            }
        }
        // call sets up (and exits the process if it fails there)
        self.fast = self.ready.recv().unwrap_or(None);
        Ok(())
    }

    fn record(&mut self, rec: Record) {
        // the BCF writer and reader keep these widths
        let r = Record {
            rid: rec.rid,
            pos: rec.pos as i32 as i64,
            rlen: rec.rlen as i32 as i64,
            qual: rec.qual,
            n_info: rec.n_info & 0xffff,
            n_allele: rec.n_allele & 0xffff,
            n_sample: rec.n_sample & 0xffffff,
            n_fmt: rec.n_fmt & 0xff,
            shared: rec.shared,
            indiv: rec.indiv,
            ..Default::default()
        };
        self.batch.items.push(Entry::Rec(r));
        if self.batch.items.len() >= BATCH {
            self.flush();
        }
    }

    fn snp_site(&mut self, site: SnpSite) -> bool {
        let Some(cfg) = &self.fast else { return false };
        self.n_snp += 1;
        let took = fast_site(cfg, &site, self.nsmpl, &mut self.batch, &mut self.scratch);
        if took {
            self.n_fast += 1;
            if self.batch.items.len() >= BATCH {
                self.flush();
            }
        }
        took
    }
}

unsafe extern "C" {
    fn drand48() -> f64;
}

/// The fast path at a SNP site, decided from the reads before bcf_call_glfgen. In every case no read passing
/// glfgen's filters shows an A/C/G/T base other than REF: bcf_call_combine then returns before the bias statistics
/// (has_alt false), so skipping it leaves bcf_call_t as the full path leaves it for the position's indel record
/// (which reuses MQSBZ and BQBZ from the last SNP site that computed them). The full path's record would then be
/// dropped by call before anything else (-V snps; REF N without -M), or be [REF,<*>] and come out of mcall as a
/// REF-only site (return 1, PL and QS removed, genotypes as mcall_set_ref_genotypes sets them) that gvcf_write
/// takes into a block:
///  - [REF,<*>]: every read passing glfgen's filters (not a deletion or ref skip, mapped, base quality after the
///    neighbour cap >= min BQ) shows REF or N in every sample. Only A/C/G/T add to QS, so every ALT's QS is 0 and
///    bcf_call_combine lists REF and the unseen allele <*> (with REF in A/C/G/T its loop always stops early);
///  - REF in A/C/G/T (an N REF is dropped by call, or with -M takes the full path);
///  - mcall keeps REF only: errmod's genotype scores here are q(RR) = S(N), q(XX) = S(R)+S(N) (f32 sums of the
///    non-negative bsum terms, in index order) and q(RX) = 3.0103 c(R) + S(N), so PL(<*><*>) >= PL(RR) in every
///    sample; after set_pdg P(D|<*><*>) <= P(D|RR) (pl2p decreasing, one normalisation; a sample with PL 0,0,0 has
///    every pdg 0 and drops out of both sums), the two-allele terms are skipped (<*> has QS 0), and with the prior
///    theta < 0 (call checks it) <*>/<*> never beats REF/REF in mcall_find_best_alleles;
///  - the genotype: PL is 0,0,0 (missing genotype) exactly when c(R), the REF bases errmod counts (all of them, or
///    the first 255 after its drand48 shuffle), is 0: with c(R) >= 1, PL(REF/<*>) >= 3;
///  - min FORMAT/DP (the passing reads) in a --gvcf range (dp_range > 0): the record is collapsed into a block,
///    whether it extends the open one or starts a new one.
/// glfgen's side effects are kept: errmod's drand48 draws (more than 255 passing reads in a sample) and the
/// epos/sc_len assertions. Everything else (variant sites, sites below the first DP range) takes the full path.
fn fast_site(cfg: &FastCfg, site: &SnpSite, nsmpl: usize, batch: &mut Batch, scratch: &mut Vec<Vec<u8>>) -> bool {
    let ref4 = SEQ_NT16_INT[site.ref16 as usize] as i32;
    let drop = cfg.drop_snps || (ref4 == 4 && cfg.acgt_only);
    let ranges = match &cfg.gvcf {
        Some(r) if !drop && ref4 < 4 => r,
        _ if drop => &Vec::new(),
        _ => return false,
    };
    if site.plp.len() != nsmpl {
        return false;
    }
    if scratch.len() < nsmpl {
        scratch.resize(nsmpl, Vec::new());
    }
    let bca = site.bca;
    let check_pos = bca.fmt_flag & (B2B_INFO_RPBZ | B2B_INFO_VDB | B2B_INFO_SCBZ) != 0;
    // pass 1: glfgen's read filters; the bases (REF 0, N 1) of the passing reads in their order
    for (s, pl) in site.plp.iter().enumerate() {
        let bases = &mut scratch[s];
        bases.clear();
        for p in pl {
            let b = &site.nodes[p.node].b;
            if p.is_refskip || b.flag & BAM_FUNMAP != 0 || p.is_del {
                continue;
            }
            let sq = seqi(b, p.qpos as usize) as i32;
            let bb = SEQ_NT16_INT[if sq != 0 { sq } else { site.ref16 } as usize] as i32;
            let mut qq = qat(b, p.qpos as usize) as i32;
            if p.qpos > 0 && qq > qat(b, p.qpos as usize - 1) as i32 + bca.delta_baseq {
                qq = qat(b, p.qpos as usize - 1) as i32 + bca.delta_baseq;
            }
            if p.qpos + 1 < b.l_qseq && qq > qat(b, p.qpos as usize + 1) as i32 + bca.delta_baseq {
                qq = qat(b, p.qpos as usize + 1) as i32 + bca.delta_baseq;
            }
            if qq < bca.min_baseq {
                continue;
            }
            if bb != ref4 && bb != 4 {
                // an ALT base: the full path (nothing has been touched yet). Even for a record call drops: its
                // bcf_call_combine would compute the bias statistics, and the position's indel record carries
                // two of them over (BQBZ and MQSBZ, which the indel branch does not compute).
                return false;
            }
            bases.push((bb == 4) as u8);
        }
    }
    let mut min_dp = i32::MAX;
    for s in 0..nsmpl {
        let n = scratch[s].len() as i32;
        if n < min_dp {
            min_dp = n;
        }
    }
    if !drop && super::gvcf::dp_range_of(ranges, min_dp) == 0 {
        return false;
    }
    // taken: glfgen's side effects, sample by sample (the assertions in read order, then errmod's shuffle)
    let off = batch.vals.len();
    for (s, pl) in site.plp.iter().enumerate() {
        if check_pos {
            for p in pl {
                let b = &site.nodes[p.node].b;
                if p.is_refskip || b.flag & BAM_FUNMAP != 0 || p.is_del {
                    continue;
                }
                let mut qq = qat(b, p.qpos as usize) as i32;
                if p.qpos > 0 && qq > qat(b, p.qpos as usize - 1) as i32 + bca.delta_baseq {
                    qq = qat(b, p.qpos as usize - 1) as i32 + bca.delta_baseq;
                }
                if p.qpos + 1 < b.l_qseq && qq > qat(b, p.qpos as usize + 1) as i32 + bca.delta_baseq {
                    qq = qat(b, p.qpos as usize + 1) as i32 + bca.delta_baseq;
                }
                if qq < bca.min_baseq {
                    continue;
                }
                let (mut sc_len, mut sc_dist) = (0i32, 0i32);
                let (epos_p, len) = get_position(p, b, &mut sc_len, &mut sc_dist);
                let epos = (epos_p as f64 / (len + 1) as f64 * (bca.npos - 1) as f64) as i32;
                if sc_len != 0 {
                    sc_len = (15.0 * sc_len as f64 / (sc_dist + 1) as f64) as i32;
                    if sc_len > 99 {
                        sc_len = 99;
                    }
                }
                if !(epos >= 0 && (epos as usize) < bca.npos) {
                    eprintln!("Assertion failed: (epos>=0 && epos<bca->npos), function bcf_call_glfgen, file bam2bcf.c, line 503.");
                    std::process::abort();
                }
                if !(sc_len >= 0 && (sc_len as usize) < bca.npos) {
                    eprintln!("Assertion failed: (sc_len>=0 && sc_len<bca->npos), function bcf_call_glfgen, file bam2bcf.c, line 504.");
                    std::process::abort();
                }
            }
        }
        let bases = &mut scratch[s];
        let mut n = bases.len();
        if n > 255 {
            // errmod_cal: a drand48 shuffle, then the first 255
            let mut i = n;
            while i > 1 {
                // SAFETY: libc drand48 (the generator errmod_cal draws from).
                let j = (unsafe { drand48() } * i as f64) as i32 as usize;
                bases.swap(j, i - 1);
                i -= 1;
            }
            n = 255;
        }
        let _ = n;
        if !drop {
            batch.vals.push(bases.len() as i32); // FORMAT/DP: the dp4 sum, one per passing read
        }
    }
    if drop {
        return true;
    }
    for s in 0..nsmpl {
        let n = scratch[s].len().min(255); // the bases errmod counts (shuffled above when there were more)
        let c_ref = scratch[s][..n].iter().filter(|&&x| x == 0).count();
        batch.vals.push((c_ref == 0) as i32);
    }
    batch.items.push(Entry::Ref { rid: site.tid, pos: site.pos, refa: b"ACGT"[ref4 as usize], off });
    true
}

impl Drop for Sink {
    fn drop(&mut self) {
        self.flush();
        self.tx = None;
        if std::env::var_os("SAMTOOLS_RS_ACCEL_STATS").is_some() && self.fast.is_some() {
            eprintln!("[mpileup-call] gvcf fast path: {} of {} SNP sites", self.n_fast, self.n_snp);
        }
    }
}

/// bcftools mpileup-call <mpileup args> -- <call args>
pub fn main_mpileup_call(args: &[String]) -> i32 {
    let Some(sep) = args.iter().position(|a| a == "--") else {
        eprintln!("Usage: bcftools mpileup-call <mpileup options> <in.bam> -- <call options>");
        return 1;
    };
    let mut mp: Vec<String> = vec!["mpileup".into()];
    mp.extend_from_slice(&args[1..sep]);
    let mut ca: Vec<String> = vec!["call".into()];
    ca.extend_from_slice(&args[sep + 1..]);

    let (tx, rx) = sync_channel::<Msg>(8);
    let (rtx, rrx) = sync_channel::<Option<FastCfg>>(1);
    let mut link = CallLink { rx, ready: rtx, got_header: false };
    let call = std::thread::spawn(move || {
        let res = super::call::run(&ca, Some(&mut link));
        let code = match res {
            Ok(NO_INPUT) => return NO_INPUT,
            Ok(c) => c,
            Err(e) => {
                eprint!("{}", e);
                255
            }
        };
        if code != 0 && !link.got_header {
            // call stopped before reading its input: in the pipe mpileup then dies of SIGPIPE at its first write
            // (call's status), unless it fails before writing anything (its own status)
            if link.open().is_some() {
                std::process::exit(code);
            }
            return NO_INPUT;
        }
        if code != 0 {
            std::process::exit(code);
        }
        0
    });
    let sink = Sink { tx: Some(tx), ready: rrx, batch: Batch::default(), fast: None, nsmpl: 0, n_fast: 0, n_snp: 0, scratch: Vec::new() };
    let mcode = super::mpileup::main_mpileup_with(&mp, Some(Box::new(sink)));
    // the sink is dropped by now: the channel is closed, call finishes
    let ccode = match call.join() {
        Ok(c) => c,
        Err(_) => 101,
    };
    if mcode != 0 || ccode == NO_INPUT {
        return mcode;
    }
    ccode
}
