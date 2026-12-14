//! The two passes of `bit normalize-reads` over the read files (see
//! bit/modules/normalize_reads.py for the approach): counting every read's anchors into a
//! sketch, then judging and writing the reads with those counts known. Reads are read on a
//! thread of their own (each mate's file on its own), judged a batch at a time on the threads set with set_threads, and kept
//! ones written as they were in the input (names, comments, qualities and all), gzipped in
//! parallel.

use crate::anchors::{anchors_into, for_each_anchor, threshold};
use crate::readio::{GzOut, Rec, base_name, cut_record, gz_member, spawn_reader};
use crate::sketch::{Cell, Sketch};
use crate::trim::{Cut, Trimmer};
use pyo3::exceptions::{PyIOError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;
use rayon::prelude::*;
use std::collections::{BinaryHeap, HashMap};
use std::hash::Hasher;
use std::io;
use std::sync::{Arc, Mutex};
use std::sync::atomic::Ordering;
use std::sync::mpsc::{Sender, sync_channel};

// reads (or pairs) judged at a time (each is judged on its own: batches change nothing but speed)
const BATCH: usize = 8192;
// kept reads are compressed this many at a time on the threads (see Outputs::write_batch)
const WRITE_CHUNK: usize = 512;
// an anchor in under this share of the reads around it (within 2k bases) is taken for a
// recurrent sequencing error, not sequence of its own (see judge_read())
const ERROR_SHARE: f64 = 0.01;
// systematic errors: an anchor in at least STRAND_MIN_READS mates, under
// STRAND_DEPTH_SHARE of the read's deepest anchor, and on one strand in under STRAND_SHARE of
// the mates holding it is taken for a systematic (strand-specific) sequencing error. Real
// sequence, a rare variant's included, is read off both strands about equally. (The strand
// counts saturate at 255, see sketch.rs.)
// Except where the low stretch around it is read off both strands too: when at least
// STRAND_NEIGHBOURS other anchors within k bases are low as well (under STRAND_DEPTH_SHARE of
// the deepest, within 2x of its count) and balanced, the one-stranded anchor is real sequence
// in a place that is hard to read. Every k-mer of a systematic error's footprint holds the
// error, so all of them are one-stranded, and the anchors just outside it are deep. At a
// hairpin, reads fail from both sides: each half of the stem is read cleanly mostly from
// its own side (one-stranded, in opposite senses) and the k-mers across the middle by the
// few reads that get through, from both (Nov 2026, an M. tuberculosis isolate at 5,400x:
// without this the reads crossing such points were held back as reads with errors and the
// assemblies broke there; one neighbour was not enough, see the tests' note).
const STRAND_MIN_READS: u32 = 20;
const STRAND_DEPTH_SHARE: f64 = 0.25;
const STRAND_SHARE: f64 = 0.1;
const STRAND_NEIGHBOURS: usize = 2;

/// whether anchor `i` of a read is a systematic (strand-specific) sequencing error (see the
/// STRAND_ constants): low against the read's deepest anchor, in enough mates, nearly all on
/// one strand, and not beside low anchors read off both strands
fn strand_error(i: usize, along: &[(u32, u64)], cells: &[Cell], deepest: f64, k: usize) -> bool {
    let low = |c: &Cell| (c.count as f64) < STRAND_DEPTH_SHARE * deepest && c.fwd + c.rev >= STRAND_MIN_READS;
    let one_stranded = |c: &Cell| (c.fwd.min(c.rev) as f64) < STRAND_SHARE * (c.fwd + c.rev) as f64;
    let (me, p, k) = (&cells[i], along[i].0, k as u32);
    if !low(me) || !one_stranded(me) {
        return false;
    }
    let balanced = along
        .iter()
        .zip(cells)
        .enumerate()
        .filter(|&(j, (a, c))| {
            j != i && a.0 + k >= p && a.0 <= p + k && low(c) && !one_stranded(c)
                && 2 * c.count >= me.count && c.count <= 2 * me.count
        })
        .count();
    balanced < STRAND_NEIGHBOURS
}
// experimental (all off by default; see Rules): a run of low anchors spanning at least
// STRETCH_SPAN_K k-mer lengths along a read is a stretch of the read's own sequence (a SNP's,
// an error's or a chimeric junction's footprint spans under 2k bases); anchors in a footprint
// run (see has_stretch()) are linked when within FOOTPRINT_LINK_K k-mer lengths of each other,
// and anchors in an error-protection run (see stretch_runs()) when within 2k
const STRETCH_SPAN_K: f64 = 2.5;
// a protected run's anchors must also be at least this share of the read's deepest anchor: at
// 8,000x a read's error-riddled tail is a run of k-mers each recurring in ~8-25 reads (0.1-0.3%
// of the depth, within 2x of each other) and spanned 2.5k, so it passed as a stretch and the
// read was kept outright (Nov 9, 2026: isolate pairs kept 2.85M -> 3.00M, kept-read errors
// 0.04% -> 0.09%); a real stretch of a 20x genome beside a 3,000x element is 0.67%, of a 15x one 0.5%
const PROTECT_SHARE: f64 = 0.003;
const FOOTPRINT_LINK_K: f64 = 0.5;
// a mixed read whose low anchors are scattered footprints (a close strain's SNPs) is kept so
// the minor strain ends near FOOTPRINT_CAP * target (see call()); the low quantile's rank is
// at least MIN_LOW_RANK_K k-mer lengths' worth of anchors (k / density each), so one footprint
// can't set a short read's depth (Nov 2026: cap 0.3 brought strain blending to bbnorm
// default's level with recovery unchanged; rank floor 19 at k 25 cut kept-read errors 3x)
const FOOTPRINT_CAP: f64 = 0.3;
const MIN_LOW_RANK_K: f64 = 1.5;
// mates' overlap past a short insert (see insert_len())
const INSERT_SEED: usize = 16;
// (the first three alone missed pairs whose read 1 ends badly: read 2's first bases pair with
// read 1's last before the insert's end, where its errors are; the later ones pair with
// better bases of both. Nov 2026: 34 reads per million gut pairs kept 6-7 adapter bases)
const INSERT_SEEDS_AT: [usize; 6] = [0, 16, 32, 48, 64, 80];
// adapters found in the reads (see found_adapters())
const FOUND_PAIRS: usize = 250_000;
const FOUND_START: usize = 12;
const FOUND_MIN: usize = 20;
const FOUND_SHARE: f64 = 0.05;
const FOUND_AGREE: f64 = 0.8;
const FOUND_MAX_LEN: usize = 40;
const INSERT_MIN: usize = 20;
// the deepest depth kept apart in the depth histograms (deeper goes in the last bin)
const MAX_DEPTH_BIN: usize = 1 << 16;
// sizing the sketch from the input (see count_anchors): after these shares of the input's
// bytes, the distinct anchors so far are extrapolated to the whole input (along the growth
// curve measured from half the share, see growth()) and the sketch
// restarted at the size that lands at SIZE_FOR_FILL full, if it's bigger; the first estimate,
// from little input, gets a margin (with 1.25 and 1.1, the islands and CAMI marine sets landed
// at 32-35%: new anchors come a little slower as the input goes on)
const SIZE_CHECKS: [(f64, f64); 2] = [(0.05, 1.1), (0.20, 1.0)];
const SIZE_FOR_FILL: f64 = 0.65;
const SIZE_STEP: usize = 64 << 10;
// the slowest growth of distinct anchors with the input that sizing assumes (see growth())
const GROWTH_MIN: f64 = 0.5;
// the sketch starts small (SKETCH_PER_GZ_BYTE in normalize_reads.py), so a size check also comes
// early once it is this full (a fuller sketch can't tell how many anchors it holds), and the
// growth curve's first point once it is PROBE_FILL full, if that comes before half the share
// An early check doesn't use up a check in SIZE_CHECKS and grows the sketch at most EARLY_GROWTH
// times: projections from the first fraction of a percent of a large input run high (new anchors
// slow down as the input goes on; one step to the projection put the gut at 29% full), so the
// sketch doubles until it lasts to a scheduled check, rereading only the little input before it
const EARLY_CHECK_FILL: f64 = 0.5;
const PROBE_FILL: f64 = 0.25;
const EARLY_GROWTH: usize = 2;

fn to_py_err(e: io::Error) -> PyErr {
    if e.kind() == io::ErrorKind::InvalidData {
        PyValueError::new_err(e.to_string())
    } else {
        PyIOError::new_err(e.to_string())
    }
}


/// where kept reads go: one file, or two for pairs, and an optional depth table
struct Outputs {
    r1: GzOut,
    r2: Option<GzOut>,
    depths: Option<GzOut>,
    // kept reads whose deciding depth is at the counters' ceiling go here instead (see COUNT_CEILING)
    over1: Option<GzOut>,
    over2: Option<GzOut>,
}

/// The sketch's counts stop at this, so sequence deeper than it looks this deep and too much of it is kept (at 200,000x,
/// three times the target, Dec 2026). With `over_1` given to normalize(), kept reads whose deciding depth is at the
/// ceiling are written apart, for the caller to normalize again on their own: what's left of them is far under the
/// ceiling, so counting them afresh gets it right (bbnorm's counters stop at the same number, and its second pass
/// hides it the same way).
const COUNT_CEILING: u32 = u16::MAX as u32;

impl Outputs {
    fn create(out1: &str, out2: Option<&str>, depth_table: Option<&str>, over1: Option<&str>, over2: Option<&str>) -> io::Result<Self> {
        let open = |p: Option<&str>| p.map(GzOut::create).transpose();
        let mut depths = match depth_table {
            Some(p) => Some(GzOut::create(p)?),
            None => None,
        };
        if let Some(d) = depths.as_mut() {
            d.push(b"read\tdepth\n")?;
        }
        Ok(Outputs {
            r1: GzOut::create(out1)?,
            r2: match out2 {
                Some(p) => Some(GzOut::create(p)?),
                None => None,
            },
            depths,
            over1: open(over1)?,
            over2: open(over2)?,
        })
    }

    /// appends reads already compressed (see gz_member): the first mates', the second mates' and the depth lines
    fn push_members(&mut self, [one, two, d, over_one, over_two]: &[Vec<u8>; 5]) -> io::Result<()> {
        self.r1.push_member(one)?;
        if let Some(o) = self.r2.as_mut() {
            o.push_member(two)?;
        }
        if let Some(o) = self.over1.as_mut() {
            o.push_member(over_one)?;
        }
        if let Some(o) = self.over2.as_mut() {
            o.push_member(over_two)?;
        }
        if let Some(o) = self.depths.as_mut() {
            o.push_member(d)?;
        }
        Ok(())
    }

    /// a judged batch's kept reads (`kept`: each read's typical depth if it's kept, and whether it goes to the
    /// over-the-ceiling files), compressed a chunk at a time across the threads and appended in order
    fn write_batch(&mut self, batch: &[Rec], kept: &[Option<(u32, bool)>]) -> io::Result<()> {
        let depths = self.depths.is_some();
        let parts: Vec<[Vec<u8>; 5]> = batch
            .par_chunks(WRITE_CHUNK)
            .zip(kept.par_chunks(WRITE_CHUNK))
            .map(|(recs, ks)| {
                let (mut one, mut two, mut d) = (Vec::new(), Vec::new(), Vec::new());
                let (mut over_one, mut over_two) = (Vec::new(), Vec::new());
                for (rec, k) in recs.iter().zip(ks) {
                    let Some((depth, over)) = k else { continue };
                    let (to1, to2) = if *over { (&mut over_one, &mut over_two) } else { (&mut one, &mut two) };
                    to1.extend_from_slice(&rec.raw1);
                    if let Some(raw) = &rec.raw2 {
                        to2.extend_from_slice(raw);
                    }
                    if depths {
                        d.extend_from_slice(base_name(&rec.raw1));
                        d.extend_from_slice(format!("\t{depth}\n").as_bytes());
                    }
                }
                [gz_member(&one), gz_member(&two), gz_member(&d), gz_member(&over_one), gz_member(&over_two)]
            })
            .collect();
        for part in &parts {
            self.push_members(part)?;
        }
        Ok(())
    }

    fn finish(self) -> io::Result<()> {
        self.r1.finish()?;
        if let Some(o) = self.r2 {
            o.finish()?;
        }
        if let Some(d) = self.depths {
            d.finish()?;
        }
        if let Some(o) = self.over1 {
            o.finish()?;
        }
        if let Some(o) = self.over2 {
            o.finish()?;
        }
        Ok(())
    }
}

/// the output side, on a thread of its own: takes each judged batch with each
/// read's typical depth if it's kept (None if not), copies the kept ones out, compresses and
/// writes them, then hands the batch back to the reader (`spent`), so judging the next batch
/// goes on meanwhile (done between batches on the judging thread, copying and compressing took
/// a third of the pass while the workers waited, Nov 2026). Gives the outputs back, unfinished, when the batches end.
#[allow(clippy::type_complexity)]
fn spawn_writer(
    mut outs: Outputs,
    spent: Sender<Vec<Rec>>,
) -> (std::sync::mpsc::SyncSender<(Vec<Rec>, Vec<Option<(u32, bool)>>)>, std::thread::JoinHandle<io::Result<Outputs>>) {
    let (tx, rx) = sync_channel::<(Vec<Rec>, Vec<Option<(u32, bool)>>)>(2);
    let handle = std::thread::spawn(move || {
        for (batch, kept) in rx {
            outs.write_batch(&batch, &kept)?;
            let _ = spent.send(batch);
        }
        Ok(outs)
    });
    (tx, handle)
}

/// running totals, for the summary
#[derive(Default)]
struct Totals {
    reads_in: u64,
    bases_in: u64,
    reads_out: u64,
    bases_out: u64,
    no_anchors: u64,
    kept_no_solid: u64,
    anchor_occurrences: u64,
    error_occurrences: u64,
    // anchors not solid by their counts taken for rare sequence, being well read (the quality rule)
    rare_occurrences: u64,
    duplicates: u64,
    // kept reads written to the over-the-ceiling files
    over_ceiling: u64,
    adapter_trimmed: u64,
    poly_g_trimmed: u64,
    bases_trimmed: u64,
    // (mates cut, bases cut) by what cut them (see Trimmed::why), and the adapters' names
    trimmed_for: HashMap<u64, (u64, u64)>,
    adapter_names: Vec<String>,
    too_short: u64,
    footprint_capped: u64,
    depth_in: Vec<u64>,  // reads (or pairs) by typical depth
    depth_out: Vec<u64>, // kept ones by what their depth comes to after normalization
    low_in: Vec<u64>,    // reads (or pairs) by the depth that decided (the low quantile)
    low_out: Vec<u64>,   // kept ones by what that depth comes to after normalization
    dup_set_bytes: usize, // the judging pass's set of thinned reads written
}

impl Totals {
    fn new() -> Self {
        Totals {
            depth_in: vec![0; MAX_DEPTH_BIN],
            depth_out: vec![0; MAX_DEPTH_BIN],
            low_in: vec![0; MAX_DEPTH_BIN],
            low_out: vec![0; MAX_DEPTH_BIN],
            ..Default::default()
        }
    }

    fn median(hist: &[u64]) -> u64 {
        let n: u64 = hist.iter().sum();
        if n == 0 {
            return 0;
        }
        let mut seen = 0;
        for (d, c) in hist.iter().enumerate() {
            seen += c;
            if 2 * seen >= n {
                return d as u64;
            }
        }
        0
    }

    fn to_dict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let d = PyDict::new(py);
        d.set_item("reads_or_pairs_in", self.reads_in)?;
        d.set_item("bases_in", self.bases_in)?;
        d.set_item("reads_or_pairs_out", self.reads_out)?;
        d.set_item("bases_out", self.bases_out)?;
        d.set_item("no_anchors", self.no_anchors)?;
        d.set_item("kept_without_solid_kmers", self.kept_no_solid)?;
        d.set_item("kmer_occurrences", self.anchor_occurrences)?;
        d.set_item("kmer_occurrences_judged_errors", self.error_occurrences)?;
        d.set_item("kmer_occurrences_rare_by_quality", self.rare_occurrences)?;
        d.set_item("duplicates_removed", self.duplicates)?;
        d.set_item("kept_over_count_ceiling", self.over_ceiling)?;
        // the kept reads' depths after normalization as (depth, reads) pairs, for adding up over rounds
        let sparse = |h: &[u64]| -> Vec<(usize, u64)> { h.iter().copied().enumerate().filter(|x| x.1 > 0).collect() };
        d.set_item("depth_out_counts", sparse(&self.depth_out))?;
        d.set_item("low_out_counts", sparse(&self.low_out))?;
        d.set_item("reads_adapter_trimmed", self.adapter_trimmed)?;
        d.set_item("reads_poly_g_trimmed", self.poly_g_trimmed)?;
        d.set_item("bases_trimmed", self.bases_trimmed)?;
        // [(what cut the reads, reads, bases)], most reads first: an adapter's name (names joined
        // by "|" where the read ended too soon to tell adapters apart), "mates_overlap" (cut to
        // the insert the mates' overlap gives, with less of the adapter there than a match
        // takes), "mates_adapter" (cut where the other mate's adapter starts), or "poly-G"
        let mut rows: Vec<(String, u64, u64)> = self
            .trimmed_for
            .iter()
            .map(|(&why, &(reads, bases))| {
                let name = match why {
                    WHY_POLY_G => "poly-G".to_string(),
                    WHY_OVERLAP => "mates_overlap".to_string(),
                    WHY_MATE => "mates_adapter".to_string(),
                    mask => (0..60)
                        .filter(|i| mask >> i & 1 == 1)
                        .map(|i| self.adapter_names.get(i).map_or("?", |n| n.as_str()))
                        .collect::<Vec<_>>()
                        .join("|"),
                };
                (name, reads, bases)
            })
            .collect();
        rows.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
        d.set_item("trimmed_for", rows)?;
        d.set_item("too_short_after_trimming", self.too_short)?;
        d.set_item("reads_footprint_capped", self.footprint_capped)?;
        d.set_item("median_depth_in", Self::median(&self.depth_in))?;
        d.set_item("median_depth_out", Self::median(&self.depth_out))?;
        d.set_item("depth_low_median_in", Self::median(&self.low_in))?;
        d.set_item("depth_low_median_out", Self::median(&self.low_out))?;
        Ok(d)
    }
}

fn bin(d: f64) -> usize {
    (d.round().max(0.0) as usize).min(MAX_DEPTH_BIN - 1)
}

fn bases(rec: &Rec) -> u64 {
    (rec.seq1.len() + rec.seq2.as_ref().map_or(0, |s| s.len())) as u64
}

/// what adapter trimming did to a read (or pair)
#[derive(Default, Clone, Copy)]
struct Trimmed {
    // mates cut for adapter read-through, and for a poly-G tail
    adapter: u8,
    poly_g: u8,
    bases: u32,
    // a mate was left shorter than k, so the read (or pair) is dropped
    short: bool,
    // per mate, what cut it (a bit per adapter by its index, or one of WHY_*; 0 if nothing)
    // and by how many bases
    why: [(u64, u32); 2],
}

const WHY_POLY_G: u64 = 1 << 63;
const WHY_OVERLAP: u64 = 1 << 62;
const WHY_MATE: u64 = 1 << 61;

/// Cuts adapter read-through (and poly-G tails) off a read (or pair), its sequences always and
/// with `raw` its records too; a read (or pair) with a mate left under k bases has its
/// sequences emptied, so it holds no anchors and is left out of both passes. A pair's mates are
/// cut to the shortest of: where each one's own adapter (or poly-G tail) starts, the insert's
/// length if the mates overlap past it (insert_len), and where the other mate's adapter starts
/// if that's a sure match, of the whole adapter (the insert ends there for both, and the
/// adapter in this one may be too full of errors to find; a match cut off by the read's end
/// is held to a looser chance, and on adapter-free reads passing those on doubled what the
/// chance ones cost).
fn trim_rec(rec: &mut Rec, t: &Trimmer, k: usize, raw: bool, fastq: bool, scratch: &mut Vec<u8>) -> Trimmed {
    let mut out = Trimmed::default();
    let insert = rec.seq2.as_ref().and_then(|s2| insert_len(&rec.seq1, s2, t));
    let own1 = t.trim_detail(&rec.seq1);
    let own2 = rec.seq2.as_ref().map(|s| t.trim_detail(s));
    let sure = |own: Option<&crate::trim::Trim>| own.filter(|o| o.sure).map(|o| o.keep);
    let (from2, from1) = (sure(own2.as_ref()), sure(Some(&own1)));
    for (m, (seq, rawrec, own, mates)) in [
        (Some(&mut rec.seq1), Some(&mut rec.raw1), Some(&own1), from2),
        (rec.seq2.as_mut(), rec.raw2.as_mut(), own2.as_ref(), from1),
    ]
    .into_iter()
    .enumerate()
    {
        let (Some(seq), Some(own)) = (seq, own) else { continue };
        let keep = own.keep.min(insert.unwrap_or(usize::MAX)).min(mates.unwrap_or(usize::MAX));
        if keep == seq.len() {
            continue;
        }
        let why = match &own.cut {
            Some(Cut::PolyG) if keep == own.keep => WHY_POLY_G,
            Some(Cut::Adapters(idx)) if keep == own.keep => idx.iter().fold(0, |mask, &i| mask | 1 << i.min(59)),
            _ if Some(keep) == insert => WHY_OVERLAP,
            _ => WHY_MATE,
        };
        out.why[m] = (why, (seq.len() - keep) as u32);
        if why == WHY_POLY_G {
            out.poly_g += 1;
        } else {
            out.adapter += 1;
        }
        out.bases += (seq.len() - keep) as u32;
        seq.truncate(keep);
        if raw && let Some(r) = rawrec {
            cut_record(r, 0, keep, fastq, scratch);
        }
    }
    if rec.seq1.len() < k || rec.seq2.as_ref().is_some_and(|s| s.len() < k) {
        rec.seq1.clear();
        if let Some(s) = rec.seq2.as_mut() {
            s.clear();
        }
        out.short = true;
    }
    out
}

/// The insert's length where a pair's mates run past it into adapter: read 1 then starts with
/// the reverse complement of read 2's start. Found from INSERT_SEED-base stretches of read 2
/// (each INSERT_SEEDS_AT in: its first, and in case of errors there or where read 1 pairs with it, later ones) in read 1, and taken
/// if the insert, at least INSERT_MIN bases and shorter than a mate, matches between the mates
/// with at most a tenth of its bases different, and what follows it in either mate starts like
/// one of the adapters (Trimmer::adapter_like; they include any found in the reads themselves,
/// see found_adapters). Without that last check, pairs from a fragment that
/// starts and ends in copies of a direct repeat were cut too: its start and end match the same
/// way, with genome sequence after them (Nov 2026: 326 reads per million gut pairs cut by over
/// 20 bases this way). (Adapter matching alone misses read-through of under 8 bases: on Zymo
/// Log, 13% of pairs whose mates overlap kept 2-5 adapter bases when it missed under 6.)
fn insert_len(s1: &[u8], s2: &[u8], t: &Trimmer) -> Option<usize> {
    overlap(s1, s2, |insert| t.adapter_like(&s1[insert..]) || t.adapter_like(&s2[insert..]))
}

/// the first insert length at which the mates overlap as insert_len describes and `take`
/// agrees to
fn overlap(s1: &[u8], s2: &[u8], take: impl Fn(usize) -> bool) -> Option<usize> {
    for at in INSERT_SEEDS_AT {
        if s2.len() < at + INSERT_SEED {
            break;
        }
        let seed = crate::kmers::revcomp(&s2[at..at + INSERT_SEED]);
        for p in memchr::memmem::find_iter(s1, &seed) {
            let insert = p + INSERT_SEED + at;
            if insert < INSERT_MIN || insert > s1.len().min(s2.len()) || insert == s1.len().max(s2.len()) {
                continue;
            }
            let rc = crate::kmers::revcomp(&s2[..insert]);
            let diff = s1[..insert].iter().zip(&rc).filter(|(a, b)| a != b).count();
            if diff * 10 <= insert && take(insert) {
                return Some(insert);
            }
        }
    }
    None
}

/// Adapters the pairs themselves show, for libraries made with ones that aren't built in:
/// (name, sequence) for read 1 and read 2, where found. Past a short insert every pair reads
/// into the same adapter, so what follows the insert where mates overlap (see insert_len;
/// here whatever follows) starts the same way in pair after pair, while what follows the
/// chance overlaps of repeats differs each time. Per mate: the commonest first
/// FOUND_START bases of what follows, if at least FOUND_MIN pairs and FOUND_SHARE of those
/// with that much following have them, and they aren't a repeat of 1-4 bases; then, over
/// the pairs within 2 mismatches of that start, each next base that FOUND_AGREE of at least
/// FOUND_MIN pairs agree on, up to FOUND_MAX_LEN (so it stops where indexes differ between
/// pairs). One that a `known` adapter already covers isn't returned.
pub fn found_adapters(pairs: &[(Vec<u8>, Vec<u8>)], known: &[(String, String)]) -> Vec<(String, String)> {
    let mut after: [Vec<&[u8]>; 2] = [Vec::new(), Vec::new()];
    for (s1, s2) in pairs {
        let long = |s: &[u8], insert: usize| s.len() >= insert + FOUND_START;
        if let Some(insert) = overlap(s1, s2, |i| long(s1, i) || long(s2, i)) {
            for (m, s) in [s1, s2].into_iter().enumerate() {
                if long(s, insert) {
                    after[m].push(&s[insert..]);
                }
            }
        }
    }
    let mut known: Vec<Vec<u8>> = known.iter().map(|(_, s)| s.as_bytes().to_vec()).collect();
    let mut out = Vec::new();
    for (m, after) in after.iter().enumerate() {
        let mut starts: HashMap<&[u8], usize> = HashMap::new();
        for a in after {
            *starts.entry(&a[..FOUND_START]).or_default() += 1;
        }
        let Some((&start, &n)) = starts.iter().max_by_key(|&(s, n)| (*n, *s)) else { continue };
        let repeat = (1..=4).any(|p| start.iter().zip(&start[p..]).all(|(a, b)| a == b));
        if n < FOUND_MIN || (n as f64) < FOUND_SHARE * after.len() as f64 || repeat {
            continue;
        }
        let same: Vec<&[u8]> = after
            .iter()
            .copied()
            .filter(|a| a[..FOUND_START].iter().zip(start).filter(|(x, y)| x != y).count() <= 2)
            .collect();
        let mut adapter = Vec::new();
        for pos in 0..FOUND_MAX_LEN {
            let mut tally = [0usize; 4];
            let mut reach = 0;
            for a in same.iter().filter(|a| a.len() > pos) {
                reach += 1;
                if let Some(c) = b"ACGT".iter().position(|&b| b == a[pos]) {
                    tally[c] += 1;
                }
            }
            let top = (0..4).max_by_key(|&c| tally[c]).unwrap();
            if reach < FOUND_MIN || (tally[top] as f64) < FOUND_AGREE * reach as f64 {
                break;
            }
            adapter.push(b"ACGT"[top]);
        }
        // covered: a known one that's the same over what they share, and no shorter (or 30 bases)
        let covered = known.iter().any(|k| {
            let shared = k.len().min(adapter.len());
            k.len() >= adapter.len().min(30)
                && k[..shared].iter().zip(&adapter).filter(|(x, y)| x != y).count() * 10 <= shared
        });
        if adapter.len() >= FOUND_START && !covered {
            out.push((format!("found_in_read_{}", m + 1), String::from_utf8(adapter.clone()).unwrap()));
            known.push(adapter);
        }
    }
    out
}

/// found_adapters() over the first FOUND_PAIRS pairs of the files
#[pyfunction]
pub fn find_adapters(
    py: Python<'_>,
    read_1: String,
    read_2: String,
    known: Vec<(String, String)>,
) -> PyResult<Vec<(String, String)>> {
    py.detach(|| -> io::Result<Vec<(String, String)>> {
        let (rx, _, _spent) = spawn_reader(read_1, Some(read_2), BATCH, None)?;
        let mut pairs = Vec::new();
        for batch in rx {
            let (batch, _) = batch?;
            for rec in batch {
                pairs.push((rec.seq1, rec.seq2.unwrap_or_default()));
            }
            if pairs.len() >= FOUND_PAIRS {
                break;
            }
        }
        Ok(found_adapters(&pairs, &known))
    })
    .map_err(|e| PyValueError::new_err(e.to_string()))
}

/// a read's (or pair's) distinct anchors, read 1's and read 2's together, each with the
/// strands its mates hold it on (bit 0: forward in a mate, bit 1: in reverse in a mate; a
/// stretch both mates hold gives both), for the sketch
fn distinct_anchors(rec: &Rec, k: usize, t: u64, out: &mut Vec<(u64, u8)>) {
    out.clear();
    for seq in std::iter::once(&rec.seq1).chain(rec.seq2.as_ref()) {
        for_each_anchor(seq, k, t, |_, h, fwd| out.push((h, if fwd { 1 } else { 2 })));
    }
    out.sort_unstable();
    out.dedup_by(|b, a| {
        if a.0 == b.0 {
            a.1 |= b.1;
            true
        } else {
            false
        }
    });
}

/// The read counts of every anchor in the reads, from the counting pass, and the judging
/// and writing pass that uses them.
#[pyclass(frozen)]
pub struct AnchorCounts {
    sketch: Arc<Sketch>,
    k: usize,
    density: u64,
    reads: u64,
    bases: u64,
    // the reads (sequences only) whose calls set the clean reads' weight, by hash
    calibration: Arc<Vec<Rec>>,
    // exact duplicates left out of the counts
    duplicates: u64,
    // memory the set of reads seen (for telling duplicates) took
    dup_set_bytes: usize,
    adapters: Option<Vec<(String, String)>>,
    // the sketch's size to begin with, how often counting restarted with a bigger one, the
    // fill the last estimate projected for the final size (0 without one), whether that
    // estimate wanted more than the cap, and the fill the sketch came out at
    initial_bytes: usize,
    restarts: u32,
    projected_fill: f64,
    projection_capped: bool,
    fill: f64,
}

/// what the sketch's size came to, and why
struct Sizing {
    bytes: usize,
    restarts: u32,
    projected_fill: f64,
    capped: bool,
}

/// how distinct anchors grow with the input, as the exponent b of insertions ~ share^b, from
/// the counts at `probe` and at (`share`, `so_far`): errors keep coming at a steady rate (b = 1),
/// but a deep sample's real anchors are mostly seen early, so extrapolating linearly from 5% of
/// a deep, diverse gut sample asked for 3x the sketch it needed (Nov 2026: 86 GB, 15% full).
/// Kept in [GROWTH_MIN, 1]; NaN without a usable probe (none, or too close to the check to fit),
/// for which the caller extrapolates linearly.
fn growth(probe: Option<(f64, f64)>, share: f64, so_far: f64) -> f64 {
    match probe {
        Some((s0, i0)) if s0 > 0.0 && i0 > 0.0 && share > s0 * 1.2 && so_far > 0.0 => {
            ((so_far / i0).ln() / (share / s0).ln()).clamp(GROWTH_MIN, 1.0)
        }
        _ => f64::NAN,
    }
}

/// the sketch size (bytes) for landing at SIZE_FOR_FILL full with `insertions` cell
/// insertions, rounded up to SIZE_STEP
fn bytes_for(insertions: f64) -> usize {
    let cells = insertions / -(1.0 - SIZE_FOR_FILL).ln();
    let bytes = (cells * crate::sketch::CELL_BYTES as f64).ceil() as usize;
    bytes.div_ceil(SIZE_STEP) * SIZE_STEP
}

/// cell insertions a sketch of `cells` cells with `filled` of them non-zero has taken (each
/// insertion lands on a cell at random, so filled = cells (1 - e^(-insertions / cells)))
fn insertions_from(filled: usize, cells: usize) -> f64 {
    let share = (filled as f64 / cells as f64).min(0.999);
    -(cells as f64) * (1.0 - share).ln()
}

/// the fill `insertions` would bring a sketch of `bytes` to
fn fill_at(insertions: f64, bytes: usize) -> f64 {
    let cells = (bytes / crate::sketch::CELL_BYTES) as f64;
    1.0 - (-insertions / cells).exp()
}

/// The counting pass: every read's (or pair's) distinct anchors, with the strands its mates
/// hold them on, into a sketch of about `sketch_bytes` (see sketch.rs). With
/// `max_sketch_bytes` the sketch is sized from the input: it starts at `sketch_bytes`, and
/// after each share of the input's bytes in SIZE_CHECKS the cells filled so far give the
/// distinct anchors so far, extrapolated to the whole input along the growth curve measured
/// between half the share and the share (see growth()); if the size that lands at SIZE_FOR_FILL full is bigger than the
/// sketch, counting starts over from the first read with that size (up to the cap, in which
/// case projection_capped says the cap wasn't enough). The share of the input the reads so
/// far make comes from where in each file the batch's last record was read
/// (reads::SeqReader::position()), not from anything the reading threads' timing changes: the
/// same input gets the same sketch, and so the same reads kept, every run.
#[pyfunction]
#[pyo3(signature = (read_1, read_2, k, density, sketch_bytes, adapters=None, max_sketch_bytes=None, progress=None))]
#[allow(clippy::too_many_arguments)]
pub fn count_anchors(
    py: Python<'_>,
    read_1: String,
    read_2: Option<String>,
    k: usize,
    density: u64,
    sketch_bytes: usize,
    adapters: Option<Vec<(String, String)>>,
    max_sketch_bytes: Option<usize>,
    progress: Option<PyRef<crate::Progress>>,
) -> PyResult<AnchorCounts> {
    if !(1..=32).contains(&k) {
        return Err(PyValueError::new_err("k must be between 1 and 32"));
    }
    let pr = crate::arc(&progress).unwrap_or_default();
    let trimmer = adapters.as_deref().map(Trimmer::new);
    py.detach(|| {
        let t = threshold(density);
        let total_bytes: u64 = std::iter::once(&read_1)
            .chain(read_2.as_ref())
            .map(|p| std::fs::metadata(p).map(|m| m.len()))
            .sum::<io::Result<u64>>()?;
        let mut sizing = Sizing { bytes: sketch_bytes, restarts: 0, projected_fill: 0.0, capped: false };
        let mut checks_done = 0;
        'pass: loop {
            let sketch = Sketch::new(sizing.bytes);
            let filled = std::sync::atomic::AtomicUsize::new(0);
            pr.reset();
            let (rx, _, spent) = spawn_reader(read_1.clone(), read_2.clone(), BATCH, Some(pr.clone()))?;
            let (mut reads, mut nbases) = (0u64, 0u64);
            // exact duplicates are counted once (which copy doesn't matter: they're the same
            // sequence), so a copy's errors don't pass for sequence seen in two reads
            let seen = Seen::new();
            let dups = std::sync::atomic::AtomicU64::new(0);
            // the CALIBRATION_READS reads with the lowest hashes so far, highest on top
            // (with their records cut to the sequence: the quality rule reads the qualities, see qual_of())
            let mut lowest: BinaryHeap<(u64, Vec<u8>, Option<Vec<u8>>, Vec<u8>, Option<Vec<u8>>)> = BinaryHeap::new();
            // (share of the input, cell insertions) at half the next check's share or at PROBE_FILL,
            // whichever comes first, for the growth curve
            let mut probe: Option<(f64, f64)> = None;
            let mut early_done = false;
            for batch in rx {
                let (mut batch, consumed_bytes) = batch?;
                reads += batch.len() as u64;
                nbases += batch.iter().map(bases).sum::<u64>();
                if let Some(t) = &trimmer {
                    batch.par_iter_mut().for_each(|rec| {
                        trim_rec(rec, t, k, false, false, &mut Vec::new());
                    });
                }
                let hashes: Vec<u64> = batch.par_iter().map(|r| seq_hash(r, CALIBRATION_SEED)).collect();
                for (rec, h) in batch.iter().zip(hashes) {
                    if rec.seq1.is_empty() {
                        continue;
                    }
                    if lowest.len() < CALIBRATION_READS || h < lowest.peek().unwrap().0 {
                        lowest.push((h, rec.seq1.clone(), rec.seq2.clone(), cut_raw(&rec.raw1, &rec.seq1),
                                     rec.seq2.as_ref().zip(rec.raw2.as_ref()).map(|(s, r)| cut_raw(r, s))));
                        if lowest.len() > CALIBRATION_READS {
                            lowest.pop();
                        }
                    }
                }
                let new_cells: usize = batch
                    .par_iter()
                    .map_init(Vec::new, |hs, rec| {
                        if rec.seq1.is_empty() {
                            return 0; // too short after trimming
                        }
                        if !seen.first(seq_hash(rec, DUP_SEED)) {
                            dups.fetch_add(1, Ordering::Relaxed);
                            return 0;
                        }
                        distinct_anchors(rec, k, t, hs);
                        sketch.add_all(hs)
                    })
                    .sum();
                filled.fetch_add(new_cells, Ordering::Relaxed);
                let _ = spent.send(batch);
                if let Some(cap) = max_sketch_bytes
                    && checks_done < SIZE_CHECKS.len()
                    && total_bytes > 0
                {
                    let consumed = consumed_bytes.min(total_bytes) as f64 / total_bytes as f64;
                    let (share, margin) = SIZE_CHECKS[checks_done];
                    let now_filled = filled.load(Ordering::Relaxed);
                    let fill_now = now_filled as f64 / sketch.cells_total() as f64;
                    if probe.is_none() && (consumed >= share / 2.0 || fill_now >= PROBE_FILL) && consumed > 0.0 {
                        probe = Some((consumed, insertions_from(now_filled, sketch.cells_total())));
                    }
                    let scheduled = consumed >= share;
                    if (scheduled || (fill_now >= EARLY_CHECK_FILL && !early_done)) && consumed > 0.0 {
                        if scheduled {
                            checks_done += 1;
                        } else {
                            early_done = true;
                        }
                        let so_far = insertions_from(now_filled, sketch.cells_total());
                        let b = growth(probe, consumed, so_far);
                        let b = if b.is_nan() { 1.0 } else { b };
                        let projected = so_far * (1.0 / consumed).powf(b) * margin;
                        if scheduled {
                            probe = None;
                        }
                        let wanted = bytes_for(projected);
                        let step = if scheduled { usize::MAX } else { sizing.bytes.saturating_mul(EARLY_GROWTH) };
                        let next = wanted.min(step).min(cap.max(sizing.bytes));
                        sizing.capped = wanted > cap.max(sizing.bytes);
                        sizing.projected_fill = fill_at(projected, next.max(sizing.bytes));
                        if next > sizing.bytes {
                            sizing.bytes = next;
                            sizing.restarts += 1;
                            drop(spent);
                            continue 'pass;
                        }
                    }
                }
            }
            let dup_set_bytes = seen.bytes();
            drop(seen);
            let fill = sketch.fill();
            return Ok(AnchorCounts {
                duplicates: dups.into_inner(),
                dup_set_bytes,
                adapters,
                sketch: Arc::new(sketch),
                k,
                density,
                reads,
                bases: nbases,
                calibration: Arc::new(
                    {
                        let mut v = lowest.into_sorted_vec();
                        v.dedup_by_key(|x| x.0);
                        v
                    }
                    .into_iter()
                    .map(|(_, seq1, seq2, raw1, raw2)| Rec { seq1, seq2, raw1, raw2 })
                    .collect(),
                ),
                initial_bytes: sketch_bytes,
                restarts: sizing.restarts,
                projected_fill: sizing.projected_fill,
                projection_capped: sizing.capped,
                fill,
            });
        }
    })
    .map_err(to_py_err)
}

/// seeds the hash that tells exact duplicates (pairs whose two sequences both match an earlier
/// pair's), apart from the coin's and the calibration's
const DUP_SEED: u64 = 0xD0B1_E5EE_D5A3_17C9;
const DUP_SHARDS: usize = 1024;

/// the hashes of the reads (or pairs) seen so far, for telling exact duplicates, which add no
/// sequence: PCR and optical copies, mostly, whose errors would otherwise look like sequence
/// seen in two reads. Sharded so the counting threads rarely wait on each other.
struct Seen(Vec<Mutex<rustc_hash::FxHashSet<u64>>>);

impl Seen {
    fn new() -> Self {
        Seen((0..DUP_SHARDS).map(|_| Mutex::new(Default::default())).collect())
    }
    /// true the first time `h` is offered
    fn first(&self, h: u64) -> bool {
        self.0[(h >> 54) as usize % DUP_SHARDS].lock().unwrap().insert(h)
    }
    /// about the memory the set takes
    fn bytes(&self) -> usize {
        self.0.iter().map(|m| set_bytes(m.lock().unwrap().capacity())).sum()
    }
}

/// about the memory a hash set of u64s with `capacity` takes: hashbrown rounds its buckets up
/// to a power of two at 7/8 load, 8 bytes each plus a control byte
fn set_bytes(capacity: usize) -> usize {
    if capacity == 0 {
        return 0;
    }
    (capacity * 8 / 7).next_power_of_two() * 9
}

/// what judging a read (or pair) with known counts comes to
struct Call {
    keep_prob: f64,
    typical: u32,
    // the depth that decided: the solid anchors' count at the novel_fraction quantile
    low: u32,
    occurrences: u64,
    errors: u64,
    has_anchors: bool,
    has_solid: bool,
    // keep_prob was raised for a minor branch
    minor: bool,
    // keep_prob was capped for scattered footprints (see call())
    footprint: bool,
    // the quality rule's counts (see judge_read())
    q: [u64; 4],
}

#[derive(Clone, Copy)]
struct Rules {
    k: usize,
    t: u64,
    target: f64,
    novel_fraction: f64,
    minor_ratio: f64,
    minor_reads: u32,
    minor_anchors: usize,
    minor_cap: f64,
    min_reads: u32,
    error_share: f64,
    // the low quantile's rank is at least this many anchors (MIN_LOW_RANK_K * k / density: so
    // one footprint can't set a short read's depth); a read with fewer solid anchors is judged
    // by its median. 0 (with the minor-branch rescue) turns it off
    min_low_rank: usize,
    // EXPERIMENT (quality rule): an anchor not solid by its counts whose bases all have at least this quality is
    // sequence of its own seen rarely, not an error, and counts as solid at its own count (0 = off)
    qual_min: u8,
}

/// the median of `v` (sorted in place), 0 for none
fn median(v: &mut [u32]) -> u32 {
    if v.is_empty() {
        return 0;
    }
    let mid = v.len() / 2;
    *v.select_nth_unstable(mid).1
}

/// The target the user gives is a READ depth; reads are judged by how many reads (or pairs) hold each k-mer, and a read of
/// L bases covers a k-mer's position fully L - k + 1 times in L, so a k-mer depth c is a read depth of c * L / (L - k + 1).
/// TARGET_CAL is the rest: what the reads kept for their own low stretches, and a read kept while any of its k-mers is
/// short, come to. Measured as kept read depth over the depth aimed at (see GRADIENT) on the single genomes over the
/// target of a simulated set (Nov 2026, 45 genomes, 2 x 150 reads, k 25, target 100: 11 genomes at 125-1,667x kept
/// 1.19 times the aim with TARGET_CAL at 1.153, the same at a target of 84, so 1.153 / 1.19).
const TARGET_CAL: f64 = 0.969;

/// the k-mer depth to aim at for a read depth of `target` (see TARGET_CAL); `mean_len` is the mean read (mate) length
fn kmer_target(target: f64, k: usize, mean_len: f64) -> f64 {
    let full = (mean_len - k as f64 + 1.0).max(1.0) / mean_len.max(k as f64);
    (target * TARGET_CAL * full).max(1.0)
}

/// Above the target a read is aimed at target * (depth / target)^GRADIENT, not at the target itself, so a genome
/// many times deeper than another stays a little deeper after thinning (at a target of 8, a 100x genome ends near 9x):
/// thinned to the very same depth, two related genomes' shared stretches are assembled as an even mix of both. 0.10
/// and over kept more reads and improved nothing (Nov 2026).
const GRADIENT: f64 = 0.05;

/// a read's anchors as (position, read count), in read order; each is solid when it's in at
/// least min_reads reads and at least ERROR_SHARE of its neighbors' typical count (an error's
/// neighbors are the same sequence without it): the median of those within 2k bases of it
/// that are at least ERROR_SHARE of the deepest of them. Errors among its neighbors are left
/// out because errors close together vouched for each other: with the median of all of them,
/// two errors close together brought it down to the errors' own counts, and with their upper
/// quartile three or more still did, so at 1,000x, where an error recurs in 2-4 reads, those
/// errors passed as solid, set the read's least-covered depth, and reads holding them were kept
/// at 1.4 (and earlier 3-6) times the rate of clean ones (Oct 2026). Adds (hash, count, solid)
/// for each to `out`
fn judge_read(seq: &[u8], qual: Option<&[u8]>, r: &Rules, sketch: &Sketch, mate: u8,
              along: &mut Vec<(u32, u64)>, cells: &mut Vec<Cell>, out: &mut Vec<(u64, u32, bool)>,
              spans: &mut Vec<(u32, u32, u8)>) -> [u64; 4] {
    // returns, where the quality rule applies: the anchors it took for rare sequence (solid for the read's depth, still
    // errors for holding back reads with errors: one well-read error mustn't lift a deep read's penalty), all the
    // anchors not solid by their counts (strand errors apart), and of the anchors solid by their counts those
    // well read, and all of them
    let mut rescued = 0u64;
    let (mut by_count, mut solid_clean, mut solid_all) = (0u64, 0u64, 0u64);
    anchors_into(seq, r.k, r.t, along);
    sketch.get_all(along.iter().map(|a| a.1), cells);
    let counts: Vec<u32> = cells.iter().map(|c| c.count).collect();
    // only an anchor under ERROR_SHARE of the read's deepest one can be under that share of
    // those around it, so most skip the closer look
    let deepest = counts.iter().copied().max().unwrap_or(0) as f64;
    // an anchor the neighbour-ratio rule would call an error isn't one when it's in a run of
    // anchors within 2x of each other (all in min_reads+ reads and at least PROTECT_SHARE of the
    // deepest) spanning STRETCH_SPAN_K k-mer lengths: a 20x genome's sequence next to a 3,000x
    // element
    let floor = r.min_reads.max((PROTECT_SHARE * deepest).ceil() as u32);
    let protected = stretch_runs(along, &counts, r.k, floor);
    let reach = 2 * r.k as u32;
    let mut lo = 0;
    let mut near = Vec::new();
    // bases under the quality floor before each position (only with the quality rule and qualities at hand)
    let low_before: Option<Vec<u16>> = qual.filter(|q| r.qual_min > 0 && q.len() == seq.len()).map(|q| {
        let mut v = Vec::with_capacity(q.len() + 1);
        let mut n = 0u16;
        v.push(0);
        for &b in q {
            n += (b.saturating_sub(33) < r.qual_min) as u16;
            v.push(n);
        }
        v
    });
    for (i, &(p, h)) in along.iter().enumerate() {
        while along[lo].0 + reach < p {
            lo += 1;
        }
        let c = counts[i];
        let strand = strand_error(i, along, cells, deepest, r.k);
        let solid = if strand { Some(false) } else { None };
        let solid = match solid {
            Some(s) => s,
            None if (c as f64) >= r.error_share * deepest => c >= r.min_reads,
            None => {
                let window = along[lo..]
                    .iter()
                    .zip(&counts[lo..])
                    .take_while(|(a, _)| a.0 <= p + reach)
                    .map(|(_, c)| *c);
                let top = window.clone().max().unwrap_or(0) as f64;
                near.clear();
                near.extend(window.filter(|&c| (c as f64) >= r.error_share * top));
                let local = median(&mut near) as f64;
                c >= r.min_reads
                    && ((c as f64) >= r.error_share * local || protected.get(i).copied().unwrap_or(false))
            }
        };
        // the quality rule: not solid by its counts (and not a strand-specific error), every base of it well read
        let clean = low_before.as_ref().is_some_and(|v| {
            let (a, b) = (p as usize, (p as usize + r.k).min(v.len() - 1));
            v[b] == v[a]
        });
        let rescue = !solid && !strand && c >= 1 && clean;
        rescued += rescue as u64;
        if low_before.is_some() && !strand {
            by_count += !solid as u64;
            solid_all += solid as u64;
            solid_clean += (solid && clean) as u64;
        }
        let solid = solid || rescue;
        out.push((h, c, solid));
        if solid {
            spans.push((p, c, mate));
        }
    }
    [rescued, by_count, solid_clean, solid_all]
}

/// which of a read's anchors (as (position, hash) with their counts) are in a run of anchors
/// in min_reads+ reads, within 2x of each other's counts and within 2k bases of the one
/// before, spanning at least STRETCH_SPAN_K k-mer lengths (first anchor's start to last one's
/// end): a stretch of sequence read at one depth, whatever the depth around it. Anchors under
/// min_reads (errors whatever else) neither join nor break a run
fn stretch_runs(along: &[(u32, u64)], counts: &[u32], k: usize, min_reads: u32) -> Vec<bool> {
    let mut protected = vec![false; along.len()];
    let mut run: Vec<usize> = Vec::new();
    let (mut lo, mut hi, mut last) = (0u32, 0u32, 0u32);
    let span_ok = |run: &[usize]| -> bool {
        let first = along[run[0]].0;
        let end = along[*run.last().unwrap()].0 + k as u32;
        (end - first) as f64 >= STRETCH_SPAN_K * k as f64
    };
    for (i, (&(p, _), &c)) in along.iter().zip(counts).enumerate() {
        if c < min_reads {
            continue;
        }
        let joins = !run.is_empty() && p <= last + 2 * k as u32 && 2 * c >= hi && c <= 2 * lo;
        if !joins {
            if !run.is_empty() && span_ok(&run) {
                for &j in &run {
                    protected[j] = true;
                }
            }
            run.clear();
            lo = c;
            hi = c;
        }
        lo = lo.min(c);
        hi = hi.max(c);
        last = p;
        run.push(i);
    }
    if !run.is_empty() && span_ok(&run) {
        for &j in &run {
            protected[j] = true;
        }
    }
    protected
}

/// whether a read's solid anchors (as (position, count, mate), in read order) that are low
/// (at most half `typical`) include a run, within one mate and each anchor within
/// FOOTPRINT_LINK_K k-mer lengths of the one before, spanning at least STRETCH_SPAN_K k-mer
/// lengths: a stretch of the read's own sequence rather than SNPs' footprints. (Linking at
/// half k: two SNPs' footprints merge only when under about 1.5k apart; linked at 2k, SNPs
/// up to 3k apart would, and at 1% divergence many are.)
fn has_stretch(spans: &[(u32, u32, u8)], typical: u32, k: usize) -> bool {
    let link = (FOOTPRINT_LINK_K * k as f64).ceil() as u32;
    let need = STRETCH_SPAN_K * k as f64;
    let mut run: Option<(u32, u32, u8)> = None; // first position, last position, mate
    for &(p, c, mate) in spans {
        if (c as f64) > 0.5 * typical as f64 {
            continue;
        }
        run = match run {
            Some((first, last, m)) if m == mate && p <= last + link => Some((first, p, m)),
            _ => Some((p, p, mate)),
        };
        if let Some((first, last, _)) = run
            && (last + k as u32 - first) as f64 >= need
        {
            return true;
        }
    }
    false
}

/// a stand-in FASTQ record for `seq` (cut by trimming or not) with the qualities of its bases from `raw`, or nothing
/// if `raw` has none
fn cut_raw(raw: &[u8], seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    if raw.first() == Some(&b'@')
        && let Some(q) = raw.trim_ascii_end().rsplit(|&b| b == b'\n').next()
        && q.len() >= seq.len() && !seq.is_empty()
    {
        out.extend_from_slice(b"@\n");
        out.extend_from_slice(seq);
        out.extend_from_slice(b"\n+\n");
        out.extend_from_slice(&q[..seq.len()]);
        out.push(b'\n');
    }
    out
}

// the quality rule is off when, among at least QUAL_CHECK_MIN sure errors in the calibration reads, the share well
// read is at least QUAL_CHECK_RATIO of the solid anchors' (Dec 2026: isolates 0.09-0.36 of it, a marine metagenome,
// whose "errors" include real rare variants, 0.61; a file with every quality the same, 1)
const QUAL_MIN: u8 = 20;
const QUAL_CHECK_MIN: u64 = 1000;
const QUAL_CHECK_RATIO: f64 = 0.8;

/// a FASTQ record's quality line, if it has one as long as the sequence
fn qual_of(raw: &[u8], len: usize) -> Option<&[u8]> {
    if raw.first() != Some(&b'@') || len == 0 {
        return None;
    }
    let line = raw.trim_ascii_end().rsplit(|&b| b == b'\n').next()?;
    (line.len() == len).then_some(line)
}

/// How likely a read (or pair) is to be kept, from its anchors' read counts in the whole input
/// (both mates' together). Anchors that aren't solid (see judge_read) are errors and count for
/// nothing. The read's depth is that of its solid anchors at the novel_fraction quantile (the
/// 25% least covered, by default), not their median, so a read is judged by its least-covered
/// part; it's kept with probability target / that depth (always, at or under the target).
/// With minor_anchors of its solid anchors on a minor branch (in minor_reads+ reads, at
/// minor_ratio to half the read's typical depth), it's kept with at least probability
/// minor_cap / the branch's depth. A read with anchors but none solid is in no more than one
/// or two reads' worth of anything, and is kept.
fn call(rec: &Rec, r: &Rules, sketch: &Sketch, along: &mut Vec<(u32, u64)>, cells: &mut Vec<Cell>,
        all: &mut Vec<(u64, u32, bool)>, spans: &mut Vec<(u32, u32, u8)>) -> Call {
    all.clear();
    spans.clear();
    let mut q = judge_read(&rec.seq1, qual_of(&rec.raw1, rec.seq1.len()), r, sketch, 0, along, cells, all, spans);
    if let Some(s2) = &rec.seq2 {
        let q2 = judge_read(s2, rec.raw2.as_deref().and_then(|raw| qual_of(raw, s2.len())), r, sketch, 1, along, cells, all, spans);
        for i in 0..4 {
            q[i] += q2[i];
        }
    }
    let occurrences = all.len() as u64;
    let errors = all.iter().filter(|a| !a.2).count() as u64 + q[0];
    if all.is_empty() {
        return Call { keep_prob: 0.0, typical: 0, low: 0, occurrences, errors, has_anchors: false, has_solid: false,
                      minor: false, footprint: false, q };
    }
    // distinct anchors (a stretch both mates hold counts once), solid if any copy is
    all.sort_unstable_by_key(|a| (a.0, !a.2));
    all.dedup_by_key(|a| a.0);
    let mut solid: Vec<u32> = all.iter().filter(|a| a.2).map(|a| a.1).collect();
    if solid.is_empty() {
        return Call { keep_prob: 1.0, typical: 0, low: 0, occurrences, errors, has_anchors: true, has_solid: false,
                      minor: false, footprint: false, q };
    }
    solid.sort_unstable();
    let n = solid.len();
    let typical = solid[n / 2];
    let rank = ((r.novel_fraction * n as f64).ceil() as usize).clamp(1, n);
    let low_count = if r.min_low_rank > 0 && n < r.min_low_rank { typical } else { solid[rank.max(r.min_low_rank) - 1] };
    let low = low_count.max(1) as f64;
    // over the target a read is aimed a little above it, more the deeper it is (see GRADIENT)
    let aim = |d: f64| if d > r.target { r.target * (d / r.target).powf(GRADIENT) } else { r.target };
    let mut p = (aim(low) / low).min(1.0);
    // a mixed read (typical depth at or over the target, low quantile at most half the typical
    // depth) whose low anchors form no run spanning STRETCH_SPAN_K k-mer lengths holds
    // scattered footprints (a close strain's SNPs), not a stretch of its own sequence, and is
    // kept with probability max(target / typical, FOOTPRINT_CAP * target / low), so the minor
    // strain ends near FOOTPRINT_CAP * target instead of at the target (when it's over the
    // target) or at its own depth (when under). Not with the minor-branch rescue
    // (--retain-more-rare-variants), which trades exactly this blending for more recovery
    let mut footprint = false;
    if r.minor_anchors == 0 && typical as f64 >= r.target && low <= 0.5 * typical as f64
        && !has_stretch(spans, typical, r.k)
    {
        let t = aim(typical as f64);
        p = (t / typical as f64).max(FOOTPRINT_CAP * t / low).min(1.0);
        footprint = true;
    }
    let mut minor = false;
    if r.minor_anchors > 0 {
        let lo_d = (r.minor_ratio * typical as f64).max(r.minor_reads as f64);
        let hi_d = 0.5 * typical as f64;
        let mut branch: Vec<u32> = solid
            .iter()
            .copied()
            .filter(|&c| c as f64 >= lo_d && c as f64 <= hi_d)
            .collect();
        if branch.len() >= r.minor_anchors {
            let d = median(&mut branch).max(1) as f64;
            let q = (r.minor_cap / d).min(1.0);
            if q > p {
                p = q;
                minor = true;
            }
        }
    }
    Call { keep_prob: p, typical, low: low_count, occurrences, errors, has_anchors: true, has_solid: true, minor, footprint, q }
}

/// how many reads (or pairs), sampled evenly from the whole input in the counting pass, set
/// the share of thinned reads holding an error (see share_with_errors())
const CALIBRATION_READS: usize = 200_000;
/// seeds the hash picking them (apart from the keep coin's, so being sampled says nothing about
/// being kept)
const CALIBRATION_SEED: u64 = 0x5EED_CA11_B4A7_E5A1;

/// The share of the reads being thinned (kept with probability under 1, not for a minor branch) that hold an
/// anchor judged an error, weighted by keep probability, among CALIBRATION_READS reads sampled from the whole
/// input: those with the lowest hashes of their sequence, so the same reads whatever the order, threads or
/// batches. (It was the input's first reads, until Oct 31, 2026: files often start with poorer reads, from the
/// edges of tiles, and an isolate subsample's first 200,000 pairs put it far over what a sample from the whole
/// file gave.) It sets how far reads with errors are held back (see the judging pass).
fn share_with_errors(calls: &[Call]) -> f64 {
    let (mut with_errors, mut all) = (0.0, 0.0);
    for c in calls.iter().filter(|c| thinned(c)) {
        all += c.keep_prob;
        if c.errors > 0 {
            with_errors += c.keep_prob;
        }
    }
    if all == 0.0 { 0.0 } else { with_errors / all }
}

/// Reads with an error k-mer are kept at this share of the keep probability of reads without one where reads are
/// thinned (lower gained nothing, Oct 2026)
const ERROR_WEIGHT: f64 = 0.1;

/// A thinned read's keep probability with reads holding an error held back: a share `e` of the thinned reads hold one
/// (share_with_errors), so the clean ones are kept at p x (1 - e w) / (1 - e), at most 1, to keep the same number
/// of reads, and those with errors at w x p, or more where clean reads reach 1 and can't make up the rest. Reads
/// not thinned keep p.
fn weighted_keep_prob(c: &Call, e: f64) -> f64 {
    let p = c.keep_prob;
    if !thinned(c) || e <= 0.0 || e >= 1.0 {
        return p;
    }
    let clean = (p * (1.0 - e * ERROR_WEIGHT) / (1.0 - e)).min(1.0);
    if c.errors == 0 {
        return clean;
    }
    (p * ERROR_WEIGHT).max((p - (1.0 - e) * clean) / e).min(1.0)
}

fn thinned(c: &Call) -> bool {
    c.has_solid && c.keep_prob < 1.0 && !c.minor
}

/// a number in [0, 1) from the read's own sequence and `seed`, the same whatever the order
/// or threads
fn coin(rec: &Rec, seed: u64) -> f64 {
    (seq_hash(rec, seed) >> 11) as f64 / (1u64 << 53) as f64
}

/// a 64-bit hash of the read's own sequence and `seed`
fn seq_hash(rec: &Rec, seed: u64) -> u64 {
    let mut h = rustc_hash::FxHasher::default();
    h.write_u64(seed);
    h.write(&rec.seq1);
    if let Some(s2) = &rec.seq2 {
        h.write_u8(0);
        h.write(s2);
    }
    let mut x = h.finish() ^ seed.rotate_left(17);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D049BB133111EB);
    x ^ (x >> 31)
}

#[pymethods]
impl AnchorCounts {
    /// The judging and writing pass (see call()). Writes kept reads to `out_1` (and their
    /// mates to `out_2`), as they were in the input and in input order, and with
    /// `depth_table` each kept read's name and typical depth; returns the totals for the
    /// summary.
    #[pyo3(signature = (read_1, read_2, out_1, out_2, target_depth, novel_fraction=0.25,
                        minor_ratio=0.02, minor_reads=3, minor_anchors=2, min_reads=2, seed=1,
                        error_share=ERROR_SHARE, depth_table=None, over_1=None, over_2=None, progress=None))]
    #[allow(clippy::too_many_arguments)]
    fn normalize<'py>(
        &self,
        py: Python<'py>,
        read_1: String,
        read_2: Option<String>,
        out_1: String,
        out_2: Option<String>,
        target_depth: u32,
        novel_fraction: f64,
        minor_ratio: f64,
        minor_reads: u32,
        minor_anchors: usize,
        min_reads: u32,
        seed: u64,
        error_share: f64,
        depth_table: Option<String>,
        over_1: Option<String>,
        over_2: Option<String>,
        progress: Option<PyRef<crate::Progress>>,
    ) -> PyResult<Bound<'py, PyDict>> {
        if target_depth == 0 {
            return Err(PyValueError::new_err("target_depth must be 1 or greater"));
        }
        // the mean read length, from the reads sampled evenly from the whole input in the counting pass
        let (sampled, mates) = self.calibration.iter().fold((0u64, 0u64), |(b, n), r| {
            (b + r.seq1.len() as u64 + r.seq2.as_ref().map_or(0, |s| s.len() as u64), n + 1 + r.seq2.is_some() as u64)
        });
        let mean_len = if mates > 0 { sampled as f64 / mates as f64 } else { 150.0 };
        // the target as the k-mer depth it comes to; a minor branch's cap (with retain_rare_variants) is half of it
        let target = kmer_target(target_depth as f64, self.k, mean_len);
        let rules = Rules {
            k: self.k,
            t: threshold(self.density),
            target,
            novel_fraction,
            minor_ratio,
            minor_reads,
            minor_anchors,
            minor_cap: (target / 2.0).max(10.0).min(target),
            min_reads,
            error_share,
            // the rank floor and the footprint cap are off with the minor-branch rescue
            // (--retain-more-rare-variants): that mode is the earlier judging, which keeps a
            // read for a single variant footprint
            min_low_rank: if minor_anchors > 0 { 0 } else { (MIN_LOW_RANK_K * self.k as f64 / self.density as f64).ceil() as usize },
            qual_min: QUAL_MIN,
        };
        let pr = crate::arc(&progress);
        let sketch = self.sketch.clone();
        let calibration = self.calibration.clone();
        let trimmer = self.adapters.as_deref().map(Trimmer::new);
        let adapter_names: Vec<String> = self.adapters.iter().flatten().map(|(n, _)| n.clone()).collect();
        let k = self.k;
        let (totals, err_share, qual) = py
            .detach(|| -> io::Result<(Totals, f64, (i8, f64, f64))> {
                // the share of thinned reads holding an error k-mer, from the calibration sample
                let mut rules = rules;
                // the quality rule: 1 on, 0 off (the qualities don't tell errors apart), -1 no check (no qualities, or
                // too few sure errors to tell); the shares of sure errors and of solid anchors that are well read
                let mut qual = (-1i8, 0.0, 0.0);
                let err_share = {
                    let judge = |rules: &Rules| -> Vec<Call> {
                        calibration
                            .par_iter()
                            .map_init(
                                || (Vec::new(), Vec::new(), Vec::new(), Vec::new()),
                                |(along, cells, all, spans), rec| call(rec, rules, &sketch, along, cells, all, spans),
                            )
                            .collect()
                    };
                    let mut calls = judge(&rules);
                    // EXPERIMENT: are the qualities telling? In deep reads that are mostly solid, the anchors not solid
                    // by their counts are errors: the share of those that are well read, beside the share of solid ones
                    if rules.qual_min > 0 {
                        let (mut e, mut ew, mut sc, mut sa, mut n) = (0u64, 0u64, 0u64, 0u64, 0u64);
                        for c in calls.iter().filter(|c| c.has_solid && c.typical >= 10 && 4 * c.q[1] <= c.occurrences) {
                            n += 1;
                            ew += c.q[0];
                            e += c.q[1];
                            sc += c.q[2];
                            sa += c.q[3];
                        }
                        let (errs_well, solid_well) = (ew as f64 / e.max(1) as f64, sc as f64 / sa.max(1) as f64);
                        // qualities that don't tell errors from the rest (every base the same quality, say) would pass
                        // every error for rare sequence: the rule is off unless errors are clearly less often well read
                        // (and with no base under the floor at all in the sample, whatever the errors there are to go by)
                        let (low_bases, qual_bases) = calibration.par_iter().map(|rec| {
                            let quals = [qual_of(&rec.raw1, rec.seq1.len()),
                                         rec.raw2.as_ref().zip(rec.seq2.as_ref()).and_then(|(raw, s)| qual_of(raw, s.len()))];
                            quals.into_iter().flatten().fold((0u64, 0u64), |(low, all), q| {
                                (low + q.iter().filter(|&&b| b.saturating_sub(33) < rules.qual_min).count() as u64, all + q.len() as u64)
                            })
                        }).reduce(|| (0, 0), |a, b| (a.0 + b.0, a.1 + b.1));
                        let off = low_bases == 0 || (e >= QUAL_CHECK_MIN && errs_well >= QUAL_CHECK_RATIO * solid_well);
                        if qual_bases > 0 && (e >= QUAL_CHECK_MIN || low_bases == 0) {
                            qual = (!off as i8, errs_well, solid_well);
                        }
                        let _ = n;
                        if off {
                            rules.qual_min = 0;
                            calls = judge(&rules);
                        }
                    }
                    share_with_errors(&calls)
                };
                // This pass judges every read and writes the kept ones, in input order with mates together. A read at
                // or under the target is kept; one over it by a coin from its own sequence at its keep probability,
                // weighted so reads holding an error are held back (weighted_keep_prob): the same reads whatever the
                // order, threads or batches.
                let (rx, fastq, spent) = spawn_reader(read_1, read_2, BATCH, pr)?;
                let outs = Outputs::create(&out_1, out_2.as_deref(), depth_table.as_deref(), over_1.as_deref(), over_2.as_deref())?;
                let apart = over_1.is_some();
                let (to_writer, writer) = spawn_writer(outs, spent);
                let mut tot = Totals::new();
                tot.adapter_names = adapter_names.clone();
                // the hashes of the thinned reads kept so far, for writing one copy of each: all copies of a read
                // are judged alike and get the same coin, so the first copy, in input order, is the one written.
                // Copies of reads kept outright (at or under the target) are all written: where nothing's thinned,
                // the copies' depth helps assemblers keep low-coverage sequence (dropping them cost metaSPAdes 3-8%
                // of the all-reads assembly in every depth bin on a gut sample, Nov 2026), and with copies counted
                // once their errors still don't pass for sequence seen in two reads
                let mut seen: rustc_hash::FxHashSet<u64> = Default::default();
                for batch in rx {
                    let (batch, _) = batch?;
                    let mut batch = batch;
                    // trimming, judging, weighting and the hash all on the worker threads; this
                    // thread only adds up the totals
                    let verdicts: Vec<(Call, f64, bool, u64, Trimmed, u64)> = batch
                        .par_iter_mut()
                        .map_init(
                            || (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new()),
                            |(along, cells, all, spans, scratch), rec| {
                                let b_in = bases(rec);
                                let tr = match &trimmer {
                                    Some(t) => trim_rec(rec, t, k, true, fastq, scratch),
                                    None => Trimmed::default(),
                                };
                                let c = call(rec, &rules, &sketch, along, cells, all, spans);
                                let p = weighted_keep_prob(&c, err_share);
                                let keep = c.has_anchors && (p >= 1.0 || coin(rec, seed) < p);
                                let dh = if keep && c.keep_prob < 1.0 { seq_hash(rec, DUP_SEED) } else { 0 };
                                (c, p, keep, dh, tr, b_in)
                            },
                        )
                        .collect();
                    let mut kept = Vec::with_capacity(batch.len());
                    for (rec, (c, p, keep, dh, tr, b_in)) in batch.iter().zip(&verdicts) {
                        let mut keep = *keep;
                        if keep && c.keep_prob < 1.0 && !seen.insert(*dh) {
                            keep = false;
                            tot.duplicates += 1;
                        }
                        tot.reads_in += 1;
                        tot.bases_in += b_in;
                        tot.adapter_trimmed += tr.adapter as u64;
                        tot.poly_g_trimmed += tr.poly_g as u64;
                        tot.bases_trimmed += tr.bases as u64;
                        for &(why, cut) in tr.why.iter().filter(|w| w.0 != 0) {
                            let t = tot.trimmed_for.entry(why).or_default();
                            t.0 += 1;
                            t.1 += cut as u64;
                        }
                        tot.too_short += tr.short as u64;
                        tot.footprint_capped += c.footprint as u64;
                        tot.anchor_occurrences += c.occurrences;
                        tot.error_occurrences += c.errors - c.q[0];
                        tot.rare_occurrences += c.q[0];
                        if !c.has_anchors {
                            tot.no_anchors += !tr.short as u64;
                        } else {
                            tot.depth_in[bin(c.typical as f64)] += 1;
                            tot.low_in[bin(c.low as f64)] += 1;
                            if keep {
                                tot.reads_out += 1;
                                tot.bases_out += bases(rec);
                                tot.kept_no_solid += !c.has_solid as u64;
                                // (reads going to the over-the-ceiling files get their depth after normalization
                                // from the round that normalizes them again)
                                if !(apart && c.keep_prob < 1.0 && c.low >= COUNT_CEILING) {
                                    tot.depth_out[bin(c.typical as f64 * p)] += 1;
                                    tot.low_out[bin(c.low as f64 * p)] += 1;
                                }
                            }
                        }
                        let over = apart && keep && c.keep_prob < 1.0 && c.low >= COUNT_CEILING;
                        tot.over_ceiling += over as u64;
                        kept.push(keep.then_some((c.typical, over)));
                    }
                    if to_writer.send((batch, kept)).is_err() {
                        break; // the writer failed; its error comes from join below
                    }
                }
                drop(to_writer);
                let outs = writer.join().expect("writer thread panicked")?;
                outs.finish()?;
                tot.dup_set_bytes = set_bytes(seen.capacity());
                Ok((tot, err_share, qual))
            })
            .map_err(to_py_err)?;
        let d = totals.to_dict(py)?;
        d.set_item("duplicates_not_counted", self.duplicates)?;
        d.set_item("duplicate_set_bytes", self.dup_set_bytes + totals.dup_set_bytes)?;
        d.set_item("mean_read_length", mean_len)?;
        d.set_item("kmer_depth_aimed_at", rules.target)?;
        d.set_item("sketch_bytes", self.sketch.bytes())?;
        d.set_item("sketch_initial_bytes", self.initial_bytes)?;
        d.set_item("sketch_restarts", self.restarts)?;
        d.set_item("sketch_fill", self.fill)?;
        d.set_item("thinned_reads_with_errors", err_share)?;
        if qual.0 >= 0 {
            d.set_item("quality_rule_on", qual.0)?;
            d.set_item("quality_check_error_kmers_above_q20", (qual.1 * 1e4).round() / 1e4)?;
            d.set_item("quality_check_solid_kmers_above_q20", (qual.2 * 1e4).round() / 1e4)?;
        }
        Ok(d)
    }

    #[getter]
    fn reads(&self) -> u64 {
        self.reads
    }

    #[getter]
    fn bases(&self) -> u64 {
        self.bases
    }

    /// the sketch's size in bytes
    #[getter]
    fn sketch_bytes(&self) -> usize {
        self.sketch.bytes()
    }

    /// share of the sketch's cells in use
    #[getter]
    fn fill(&self) -> f64 {
        self.fill
    }

    /// how often counting started over with a bigger sketch
    #[getter]
    fn restarts(&self) -> u32 {
        self.restarts
    }

    /// the fill the last size estimate projected for the final size (0 without one)
    #[getter]
    fn projected_fill(&self) -> f64 {
        self.projected_fill
    }

    /// whether the last size estimate wanted a bigger sketch than the cap allowed
    #[getter]
    fn projection_capped(&self) -> bool {
        self.projection_capped
    }

    /// (how many reads hold each of these sequences' anchors), for checking: the sketch's
    /// count for every anchor of each sequence, in order
    fn counts_of(&self, seq: &str) -> Vec<u32> {
        let mut along = Vec::new();
        anchors_into(seq.as_bytes(), self.k, threshold(self.density), &mut along);
        along.iter().map(|a| self.sketch.get(a.1).count).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pairs_trimmed() {
        let t = Trimmer::new(&[("nextera".to_string(), "CTGTCTCTTATACACATCT".to_string())]);
        let insert = b"ACGTTGCAAGGCTTACCGATTGCAGGCTAACGTTAGC";
        let mut s1 = insert.to_vec();
        s1.extend_from_slice(b"CTGTCTCTTATACACATCTCCGAG");
        let raw1 = [b"@p\n".as_slice(), &s1, b"\n+\n", &vec![b'F'; s1.len()], b"\n"].concat();
        let mut rec = Rec { seq1: s1.clone(), raw1, seq2: Some(insert.to_vec()), raw2: Some(b"@p\nX\n+\nF\n".to_vec()) };
        let tr = trim_rec(&mut rec, &t, 25, true, true, &mut Vec::new());
        assert_eq!((tr.adapter, tr.poly_g, tr.bases, tr.short), (1, 0, 24, false));
        assert_eq!(rec.seq1, insert);
        assert!(rec.raw1.starts_with(b"@p\nACGTTGCAAG"));
        assert_eq!(rec.raw1.len(), 3 + insert.len() + 3 + insert.len() + 1);
        // left shorter than k: the pair holds nothing
        let tr = trim_rec(&mut rec, &t, 40, false, true, &mut Vec::new());
        assert!(tr.short && rec.seq1.is_empty() && rec.seq2.as_ref().unwrap().is_empty());
    }

    #[test]
    fn target_is_a_read_depth() {
        // 2 x 150 at k 25: 126 of 150 positions; the k-mer target sits under the read-depth target
        assert!((kmer_target(100.0, 25, 150.0) - 100.0 * TARGET_CAL * 126.0 / 150.0).abs() < 1e-9);
        assert!((kmer_target(100.0, 25, 150.0) - 81.4).abs() < 0.1);
        // longer k-mers or shorter reads: fewer k-mers per base read, so a lower k-mer depth for the same read depth
        assert!(kmer_target(100.0, 31, 100.0) < kmer_target(100.0, 25, 100.0));
        assert!(kmer_target(100.0, 25, 100.0) < kmer_target(100.0, 25, 250.0));
        // reads shorter than k, or a tiny target, never give less than 1
        assert!(kmer_target(1.0, 31, 20.0) >= 1.0);
    }

    #[test]
    fn strand_errors_and_hairpins() {
        let k = 25usize;
        let cell = |count, fwd, rev| Cell { count, fwd, rev };
        // anchors every 2 bases along a 3,000x read
        let along: Vec<(u32, u64)> = (0..60).map(|i| (2 * i as u32, i as u64)).collect();
        let deep = || vec![cell(3000, 255, 255); 60];
        // a systematic error's footprint: 12 anchors in ~250 mates, nearly all forward, deep sequence on both sides
        let mut cells = deep();
        for c in &mut cells[20..32] {
            *c = cell(250, 240, 10);
        }
        assert!((20..32).all(|i| strand_error(i, &along, &cells, 3000.0, k)));
        assert!(!strand_error(10, &along, &cells, 3000.0, k));
        // a hairpin: one half of the stem forward, the other reverse, the anchors across the middle balanced
        let mut cells = deep();
        for c in &mut cells[20..26] {
            *c = cell(250, 240, 12);
        }
        for c in &mut cells[26..32] {
            *c = cell(160, 85, 70);
        }
        for c in &mut cells[32..38] {
            *c = cell(230, 10, 226);
        }
        // one-stranded anchors within k bases of two balanced low ones are real
        assert!(!strand_error(25, &along, &cells, 3000.0, k) && !strand_error(32, &along, &cells, 3000.0, k));
        assert!((26..32).all(|i| !strand_error(i, &along, &cells, 3000.0, k)));
        // one balanced neighbour is not enough (an M. tuberculosis isolate: MEGAHIT NGA50 71 kb with one, 83 kb with two),
        // nor are balanced anchors at a very different depth, nor ones in too few mates
        let mut cells = deep();
        for c in &mut cells[20..32] {
            *c = cell(250, 240, 10);
        }
        cells[32] = cell(200, 100, 100);
        assert!(strand_error(31, &along, &cells, 3000.0, k));
        cells[33] = cell(40, 20, 20);
        cells[34] = cell(700, 250, 250);
        cells[19] = cell(18, 9, 9);
        assert!(strand_error(31, &along, &cells, 3000.0, k));
        cells[33] = cell(200, 100, 100);
        assert!(!strand_error(31, &along, &cells, 3000.0, k));
    }

    #[test]
    fn stretches_found_and_footprints_not() {
        let k = 25usize;
        // anchors every 2 bases; counts: a 20x stretch of 40 bases (positions 0-38 -> span 63
        // >= 62.5), then 2,000x, then one 20x footprint of a SNP (k k-mers: span 49)
        let mut along = Vec::new();
        let mut counts = Vec::new();
        for p in (0..200u32).step_by(2) {
            along.push((p, p as u64));
            counts.push(if p < 40 || (140..165).contains(&p) { 20 } else if p == 100 { 1 } else { 2000 });
        }
        let prot = stretch_runs(&along, &counts, k, 2);
        // (the 2,000x run after the footprint, 166-198, spans only 57 bases)
        assert!(along.iter().zip(&prot).all(|(&(p, _), &pr)| pr == (p < 40 || (40..=138).contains(&p) && p != 100)));
        // the same read's solid low anchors: the stretch is one, the SNP's footprint isn't
        let spans: Vec<(u32, u32, u8)> = along.iter().zip(&counts).filter(|&(_, &c)| c >= 2).map(|(&(p, _), &c)| (p, c, 0)).collect();
        assert!(has_stretch(&spans, 2000, k));
        let only_snp: Vec<(u32, u32, u8)> = spans.iter().copied().filter(|s| s.0 >= 40).collect();
        assert!(!has_stretch(&only_snp, 2000, k));
        // a stretch split across mates isn't one
        let split: Vec<(u32, u32, u8)> = spans.iter().copied().filter(|s| s.0 < 40).map(|(p, c, _)| (p, c, (p >= 20) as u8)).collect();
        assert!(!has_stretch(&split, 2000, k));
    }

    #[test]
    fn overlapping_mates_cut_to_the_insert() {
        let t = Trimmer::new(&[("nextera".to_string(), "CTGTCTCTTATACACATCT".to_string())]);
        let insert = b"ACGTTGCAAGGCTTACCGATTGCAGGCTAACGTTAGC".to_vec();
        // 3 bases of adapter: too few to match it, but the mates overlap past the insert
        let mut s1 = insert.clone();
        s1.extend_from_slice(b"CTG");
        let mut s2 = crate::kmers::revcomp(&insert);
        s2.extend_from_slice(b"CTG");
        assert_eq!(insert_len(&s1, &s2, &t), Some(insert.len()));
        let mut rec = Rec { seq1: s1, seq2: Some(s2), ..Default::default() };
        let tr = trim_rec(&mut rec, &t, 25, false, true, &mut Vec::new());
        assert_eq!((tr.adapter, tr.bases), (2, 6));
        assert_eq!(tr.why, [(WHY_OVERLAP, 3), (WHY_OVERLAP, 3)]);
        assert_eq!(rec.seq1, insert);
        // mates that don't run past each other are left alone
        assert_eq!(insert_len(&insert, &crate::kmers::revcomp(&insert), &t), None);
        // one mate a base longer than the insert, the other ending with it
        let mut s1 = insert.clone();
        s1.push(b'C');
        assert_eq!(insert_len(&s1, &crate::kmers::revcomp(&insert), &t), Some(insert.len()));
        // errors in read 2's first bases: found by a stretch further in
        let mut s2 = crate::kmers::revcomp(&insert);
        s2[3] = if s2[3] == b'A' { b'C' } else { b'A' };
        s2.extend_from_slice(b"CTGTC");
        assert_eq!(insert_len(&s1, &s2, &t), Some(insert.len()));
        // a fragment starting and ending in copies of a repeat: its ends match like a short
        // insert's, but genome sequence follows, not adapter
        let mut s1 = insert.clone();
        s1.extend_from_slice(b"GAAGAAATTCGTTAAAAAATCTCATTGTC");
        let mut s2 = crate::kmers::revcomp(&insert);
        s2.extend_from_slice(b"TTACGATCTTTTATTAGAATGCTACAATT");
        assert_eq!(insert_len(&s1, &s2, &t), None);
        // a mate with a sure adapter match cuts the other, whose adapter is past finding
        let mut s1 = insert.clone();
        s1.extend_from_slice(b"CAAACTCATATACACATAT");
        s1[..30].copy_from_slice(b"AACAACGACATATACAATCCCAAAAAAGAC");
        let mut s2 = crate::kmers::revcomp(&insert);
        s2.extend_from_slice(b"CTGTCTCTTATACACATCT");
        let mut rec = Rec { seq1: s1, seq2: Some(s2), ..Default::default() };
        let tr = trim_rec(&mut rec, &t, 25, false, true, &mut Vec::new());
        assert_eq!((tr.adapter, rec.seq1.len(), rec.seq2.as_ref().unwrap().len()), (2, insert.len(), insert.len()));
        assert_eq!(tr.why, [(WHY_MATE, 19), (1, 19)]);
    }

    #[test]
    fn adapters_found_in_the_reads() {
        // pairs with inserts of 40-99 bases of varied sequence, reading into adapters that aren't built in
        let (a1, a2) = (b"AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA".to_vec(), b"AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG".to_vec());
        let mut x = 12345u64;
        let mut base = || {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            b"ACGT"[(x >> 60) as usize % 4]
        };
        let mut pairs = Vec::new();
        for i in 0..60 {
            let insert: Vec<u8> = (0..40 + i).map(|_| base()).collect();
            let read = |adapter: &[u8], s: Vec<u8>| [s, adapter.to_vec()].concat()[..100.min(40 + i + adapter.len())].to_vec();
            pairs.push((read(&a1, insert.clone()), read(&a2, crate::kmers::revcomp(&insert))));
        }
        // and pairs from a repeat: overlapping, with something different following each
        for _ in 0..30 {
            let insert: Vec<u8> = (0..60).map(|_| base()).collect();
            let s1 = [insert.clone(), (0..30).map(|_| base()).collect()].concat();
            let s2 = [crate::kmers::revcomp(&insert), (0..30).map(|_| base()).collect()].concat();
            pairs.push((s1, s2));
        }
        let found = found_adapters(&pairs, &[("nextera".to_string(), "CTGTCTCTTATACACATCT".to_string())]);
        assert_eq!(found.len(), 2);
        assert_eq!((found[0].0.as_str(), found[0].1.as_bytes()), ("found_in_read_1", &a1[..]));
        assert_eq!(found[1].1.as_bytes(), &a2[..40]);
        // known already: not returned
        let known = [("a".to_string(), String::from_utf8(a1.clone()).unwrap()), ("b".to_string(), String::from_utf8(a2.clone()).unwrap())];
        assert!(found_adapters(&pairs, &known).is_empty());
        // too few pairs showing it
        assert!(found_adapters(&pairs[..15], &[]).is_empty());
        // with them, overlapping mates are cut to the insert
        let t = Trimmer::new(&found);
        assert_eq!(insert_len(&pairs[30].0, &pairs[30].1, &t), Some(70));
        assert_eq!(insert_len(&pairs[70].0, &pairs[70].1, &t), None);
    }

    fn c(keep_prob: f64, errors: u64, minor: bool) -> Call {
        Call { keep_prob, typical: 100, low: 100, occurrences: 10, errors, has_anchors: true, has_solid: true, minor,
               footprint: false, q: [0; 4] }
    }

    #[test]
    fn share_with_errors_goes_by_thinned_reads() {
        // thinned reads: half the keep probability on reads with errors; reads kept anyway, or for a minor
        // branch, don't count
        let calls = vec![c(0.2, 0, false), c(0.2, 3, false), c(1.0, 2, false), c(0.5, 1, true)];
        assert!((share_with_errors(&calls) - 0.5).abs() < 1e-9);
        assert_eq!(share_with_errors(&[c(1.0, 1, false)]), 0.0);
    }

    #[test]
    fn sizing_arithmetic() {
        // a sketch of 1M cells 39.3% full has taken about 0.5M insertions (1 - e^-0.5)
        let cells = 1 << 20;
        let ins = insertions_from((cells as f64 * (1.0 - (-0.5f64).exp())) as usize, cells);
        assert!((ins / cells as f64 - 0.5).abs() < 1e-3);
        // which want 0.5M / -ln(1 - SIZE_FOR_FILL) cells, 4 bytes each, in 64 KB steps
        let bytes = bytes_for(ins);
        let want = ins / -(1.0 - SIZE_FOR_FILL).ln() * 4.0;
        assert!(bytes % SIZE_STEP == 0 && (bytes as f64 / want - 1.0).abs() < 0.02);
        assert!((fill_at(ins, bytes) - SIZE_FOR_FILL).abs() < 0.01);
        // a sketch all but full gives a floor, not infinity
        assert!(insertions_from(cells, cells).is_finite());
    }

    #[test]
    fn growth_curve() {
        // insertions doubling as the share doubles: steady (errors), b = 1
        assert!((growth(Some((0.025, 100.0)), 0.05, 200.0) - 1.0).abs() < 1e-9);
        // up 1.5x for 2x the input: b = log2 1.5 = 0.585
        assert!((growth(Some((0.025, 100.0)), 0.05, 150.0) - 1.5f64.log2()).abs() < 1e-9);
        // slower than the floor is held at GROWTH_MIN, faster than steady at 1
        assert_eq!(growth(Some((0.025, 100.0)), 0.05, 110.0), GROWTH_MIN);
        assert_eq!(growth(Some((0.025, 100.0)), 0.05, 300.0), 1.0);
        // no probe, or one too close to the check: no curve (the caller goes linear)
        assert!(growth(None, 0.05, 200.0).is_nan());
        assert!(growth(Some((0.045, 100.0)), 0.05, 110.0).is_nan());
        assert!(growth(Some((0.025, 0.0)), 0.05, 110.0).is_nan());
    }

    #[test]
    fn weighting_holds_back_errors_and_keeps_the_count() {
        // a third of thinned reads with errors: clean ones up, those with errors at a tenth, the same reads in all
        for (p, e) in [(0.4, 0.3), (0.05, 0.5), (0.9, 0.5)] {
            let (clean, err) = (weighted_keep_prob(&c(p, 0, false), e), weighted_keep_prob(&c(p, 2, false), e));
            assert!(clean > p && clean <= 1.0 && err < p);
            assert!(((1.0 - e) * clean + e * err - p).abs() < 1e-12);
        }
        assert!((weighted_keep_prob(&c(0.4, 2, false), 0.3) - 0.04).abs() < 1e-12);
        // where clean reads reach 1, reads with errors make up the rest
        assert!((weighted_keep_prob(&c(0.9, 2, false), 0.5) - 0.8).abs() < 1e-12);
        // reads not thinned (kept outright, or for a minor branch) keep their probability
        assert_eq!(weighted_keep_prob(&c(1.0, 2, false), 0.3), 1.0);
        assert_eq!(weighted_keep_prob(&c(0.4, 2, true), 0.3), 0.4);
    }

    #[test]
    fn coin_is_order_free_and_spread() {
        let a = Rec { seq1: b"ACGTACGTTT".to_vec(), ..Default::default() };
        assert_eq!(coin(&a, 1), coin(&a, 1));
        assert_ne!(coin(&a, 1), coin(&a, 2));
        let n = 10_000;
        let below = (0..n)
            .filter(|i| {
                let r = Rec { seq1: format!("ACGT{i}").into_bytes(), ..Default::default() };
                coin(&r, 1) < 0.25
            })
            .count();
        assert!((2_200..2_800).contains(&below));
    }
}
