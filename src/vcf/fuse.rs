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

use super::b2b::Call as BCall;
use super::hdr::Header;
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
    /// A SNP site after bcf_call_combine, before bcf_call2bcf: true when the fast path took it (no record).
    fn snp_site(&mut self, bc: &BCall) -> bool;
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

    fn snp_site(&mut self, bc: &BCall) -> bool {
        let Some(cfg) = &self.fast else { return false };
        self.n_snp += 1;
        let took = fast_site(cfg, bc, self.nsmpl, &mut self.batch);
        if took {
            self.n_fast += 1;
            if self.batch.items.len() >= BATCH {
                self.flush();
            }
        }
        took
    }
}

/// The fast path's decision at a SNP site (bc after bcf_call_combine), from mpileup's values and call's settings.
/// The full path's record would be dropped by call before anything else (-V snps; REF N without -M), or would be
/// [REF,<*>] and come out of mcall as a REF-only site (return 1, PL and QS removed, genotypes as
/// mcall_set_ref_genotypes sets them) that gvcf_write takes into a block:
///  - alleles [REF,<*>] (n_alleles 2, the unseen allele second): no base other than REF passed glfgen's filters in
///    any sample, so every ALT has QS 0;
///  - REF is A/C/G/T (an N REF is dropped by call, or with -M takes the full path);
///  - in every sample PL(<*>/<*>) >= PL(REF/REF): then P(D|<*><*>) <= P(D|RR) after set_pdg (pl2p decreasing, the
///    same normalisation; a sample with PL 0,0,0 has every pdg 0 and drops out of both sums), the two-allele terms
///    are skipped (the <*> QS is 0), and with the prior theta < 0 (checked by call) <*>/<*> never beats REF/REF in
///    mcall_find_best_alleles, so als_new is REF only;
///  - min FORMAT/DP (the dp4 sums call2bcf writes) is in a --gvcf range (dp_range > 0), so the record is collapsed
///    into a block, whether it extends the open one or starts a new one.
/// Everything else (variant sites, indels, sites below the first DP range) takes the full path.
fn fast_site(cfg: &FastCfg, bc: &BCall, nsmpl: usize, batch: &mut Batch) -> bool {
    if cfg.drop_snps {
        return true;
    }
    if bc.ori_ref == 4 {
        return cfg.acgt_only;
    }
    let Some(ranges) = &cfg.gvcf else { return false };
    if !(bc.ori_ref >= 0 && bc.ori_ref < 4 && bc.n_alleles == 2 && bc.unseen == 1) {
        return false;
    }
    if nsmpl == 0 || bc.n != nsmpl || bc.pl.len() < 3 * nsmpl || bc.dp4.len() < 4 * nsmpl {
        return false;
    }
    let mut min_dp = i32::MAX;
    for s in 0..nsmpl {
        let pl = &bc.pl[3 * s..3 * s + 3];
        if pl[2] < pl[0] {
            return false;
        }
        let d = &bc.dp4[4 * s..4 * s + 4];
        let dp = d[0] + d[1] + d[2] + d[3];
        if dp < min_dp {
            min_dp = dp;
        }
    }
    if super::gvcf::dp_range_of(ranges, min_dp) == 0 {
        return false;
    }
    let off = batch.vals.len();
    for s in 0..nsmpl {
        let d = &bc.dp4[4 * s..4 * s + 4];
        batch.vals.push(d[0] + d[1] + d[2] + d[3]);
    }
    for s in 0..nsmpl {
        let pl = &bc.pl[3 * s..3 * s + 3];
        batch.vals.push((pl[0] == 0 && pl[1] == 0 && pl[2] == 0) as i32);
    }
    batch.items.push(Entry::Ref { rid: bc.tid, pos: bc.pos, refa: b"ACGT"[bc.ori_ref as usize], off });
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
    let sink = Sink { tx: Some(tx), ready: rrx, batch: Batch::default(), fast: None, nsmpl: 0, n_fast: 0, n_snp: 0 };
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
