//! Cutting reads where adapter read-through starts (the rules are set out in trim_read's
//! docstring in bit/modules/find_overrep.py).

/// adapters are looked for by every stretch of them this long (2 bits a base in the index)
pub const TRIM_SEED_LEN: usize = 8;
/// the fewest bases of an adapter's start cut where a read ends with them (6 until Nov 2026: a
/// read ends in one of the adapters' first 6 bases about 1 time in 1,000 by chance, which was
/// most of what was cut there, ~2,400 reads per million adapter-free pairs; at 8, ~190)
pub const TRIM_MIN_END_OVERLAP: usize = 8;
/// an adapter start cut off by the read's end has to match exactly if it's shorter than this
pub const TRIM_MIN_INEXACT: usize = 12;
/// most of an adapter match's bases that may differ, whatever its length
pub const TRIM_MAX_DIFF: f64 = 0.2;
/// A match is taken if random sequence would match that well with at most this chance per
/// placement: anywhere within a read (about 150 placements per adapter, a false cut costing
/// much of the read), at a read's start (reads starting partway into an adapter; one placement
/// per adapter offset, costing the read), or cut off by its end (one placement per length,
/// costing that many bases). Nov 2026: taking any exact 10-base stretch cut ~2,300 reads per
/// million gut pairs by over 20 bases at genome sequence, always at the same sequences.
pub const TRIM_CHANCE_WITHIN: f64 = 2e-8;
pub const TRIM_CHANCE_START: f64 = 1e-7;
pub const TRIM_CHANCE_END: f64 = 2e-6;
/// most of what follows an insert that may differ from an adapter's start for it to pass as
/// adapter (see Trimmer::adapter_like)
pub const ADAPTER_LIKE_DIFF: f64 = 0.4;
pub const POLY_G_RUN: usize = 8;

pub struct Adapter {
    pub name: String,
    pub seq: Vec<u8>,
}

/// the most mismatches over `len` bases that random sequence has at most `chance` of staying
/// within (and at most TRIM_MAX_DIFF of them), or None if even an exact match is likelier
pub fn max_mismatches(len: usize, chance: f64) -> Option<usize> {
    let mut term = 0.25f64.powi(len as i32);
    let mut total = 0.0;
    let mut best = None;
    for mm in 0..=(TRIM_MAX_DIFF * len as f64) as usize {
        if mm > 0 {
            term *= 3.0 * (len - mm + 1) as f64 / mm as f64;
        }
        total += term;
        if total > chance {
            break;
        }
        best = Some(mm);
    }
    best
}

fn code(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// whether a and b (the same length) differ at no more than `max` bases
fn within(a: &[u8], b: &[u8], max: usize) -> bool {
    let mut mm = 0;
    for (x, y) in a.iter().zip(b) {
        if x != y {
            mm += 1;
            if mm > max {
                return false;
            }
        }
    }
    true
}

pub struct Trimmer {
    pub adapters: Vec<Adapter>,
    /// which TRIM_SEED_LEN-base stretches are in an adapter (a bit each), and for those, where:
    /// (adapter, offset in it) entries of `seeds` from seed_from[stretch] up to the next one's
    seed_bits: Vec<u64>,
    seed_from: std::collections::HashMap<u32, (u32, u32)>,
    seeds: Vec<(u32, u32)>,
    /// the most mismatches a match over each length may have, by where it is (-1: no match)
    ok_within: Vec<i32>,
    ok_start: Vec<i32>,
    ok_end: Vec<i32>,
}

/// which adapter cut a read: an index into Trimmer::adapters, possibly more than one where
/// adapters share a start and the read ends too soon to tell them apart, or poly-G
#[derive(Clone, PartialEq, Eq, Hash, Debug)]
pub enum Cut {
    Adapters(Vec<usize>),
    PolyG,
}

/// what Trimmer::trim_detail found
pub struct Trim {
    pub keep: usize,
    pub cut: Option<Cut>,
    /// cut by a match of a whole adapter, or of all of one that follows the read's start (not by
    /// an adapter start cut off by the read's end, or a poly-G tail)
    pub sure: bool,
}

fn prefix_match(a: &[u8], b: &[u8]) -> usize {
    a.iter().zip(b).take_while(|(x, y)| x == y).count()
}

struct Best<'a> {
    cut: usize,
    which: Option<Vec<usize>>,
    which_seq: &'a [u8],
    sure: bool,
}

impl<'a> Best<'a> {
    fn take(&mut self, i: usize, idx: usize, a: &'a [u8], seq: &[u8], sure: bool) {
        if i < self.cut {
            self.cut = i;
            self.which = Some(vec![idx]);
            self.which_seq = a;
            self.sure = sure;
        } else if i == self.cut
            && let Some(w) = self.which.as_mut()
            && !w.contains(&idx)
        {
            // adapters can share a start (TruSeq R1 and R2 do): the longer match wins,
            // and an even one is reported as either
            let mine = prefix_match(&seq[i..], a);
            let theirs = prefix_match(&seq[i..], self.which_seq);
            if mine > theirs {
                *w = vec![idx];
                self.which_seq = a;
            } else if mine == theirs {
                w.push(idx);
            }
            self.sure |= sure;
        }
    }
}

impl Trimmer {
    pub fn new(adapters: &[(String, String)]) -> Self {
        let adapters: Vec<Adapter> = adapters
            .iter()
            .map(|(name, seq)| Adapter { name: name.clone(), seq: seq.as_bytes().to_vec() })
            .collect();
        let mut by_seed: std::collections::BTreeMap<u32, Vec<(u32, u32)>> = Default::default();
        for (idx, a) in adapters.iter().enumerate() {
            for (o, w) in a.seq.windows(TRIM_SEED_LEN).enumerate() {
                let codes: Option<Vec<usize>> = w.iter().map(|&b| code(b)).collect();
                if let Some(c) = codes {
                    let key = c.iter().fold(0u32, |k, &x| k << 2 | x as u32);
                    by_seed.entry(key).or_default().push((idx as u32, o as u32));
                }
            }
        }
        let mut seed_bits = vec![0u64; (1usize << (2 * TRIM_SEED_LEN)) / 64];
        let mut seed_from = std::collections::HashMap::new();
        let mut seeds = Vec::new();
        for (key, at) in by_seed {
            seed_bits[key as usize / 64] |= 1 << (key % 64);
            seed_from.insert(key, (seeds.len() as u32, (seeds.len() + at.len()) as u32));
            seeds.extend(at);
        }
        let longest = adapters.iter().map(|a| a.seq.len()).max().unwrap_or(0);
        let table = |chance: f64, min_len: usize| -> Vec<i32> {
            (0..=longest)
                .map(|l| if l < min_len { None } else { max_mismatches(l, chance) })
                .map(|m| m.map_or(-1, |m| m as i32))
                .collect()
        };
        Trimmer {
            adapters,
            seed_bits,
            seed_from,
            seeds,
            ok_within: table(TRIM_CHANCE_WITHIN, 0),
            ok_start: table(TRIM_CHANCE_START, 0),
            ok_end: table(TRIM_CHANCE_END, TRIM_MIN_INEXACT),
        }
    }

    /// (length kept, what cut it, if anything)
    pub fn trim(&self, seq: &[u8]) -> (usize, Option<Cut>) {
        let t = self.trim_detail(seq);
        (t.keep, t.cut)
    }

    pub fn trim_detail(&self, seq: &[u8]) -> Trim {
        let n = seq.len();
        let mut best = Best { cut: n, which: None, which_seq: b"", sure: false };
        // every stretch of the read that's in an adapter says where that adapter would start;
        // it's taken if the read matches the adapter well enough from there on
        let mask = (1u32 << (2 * TRIM_SEED_LEN)) - 1;
        let (mut key, mut valid) = (0u32, 0usize);
        for (end, &b) in seq.iter().enumerate() {
            match code(b) {
                Some(c) => {
                    key = (key << 2 | c as u32) & mask;
                    valid += 1;
                }
                None => valid = 0,
            }
            if valid < TRIM_SEED_LEN || self.seed_bits[key as usize / 64] >> (key % 64) & 1 == 0 {
                continue;
            }
            let j = end + 1 - TRIM_SEED_LEN;
            let (from, to) = self.seed_from[&key];
            for &(idx, o) in &self.seeds[from as usize..to as usize] {
                let (idx, o) = (idx as usize, o as usize);
                let a = &self.adapters[idx].seq;
                // the stretch before this one said the same already
                if o > 0 && j > 0 && seq[j - 1] == a[o - 1] {
                    continue;
                }
                let i = j.saturating_sub(o);
                if i > best.cut {
                    continue;
                }
                let skip = o.saturating_sub(j); // the adapter's bases before the read's start
                let len = (a.len() - skip).min(n - i);
                let ok = if skip > 0 {
                    self.ok_start[len]
                } else if len < a.len() {
                    self.ok_end[len]
                } else {
                    self.ok_within[len]
                };
                if ok >= 0 && within(&seq[i..i + len], &a[skip..skip + len], ok as usize) {
                    // (not sure if the read's end cuts the adapter off: those are held to a
                    // looser chance, for the few bases one costs)
                    best.take(i, idx, a, seq, skip > 0 || len == a.len());
                }
            }
        }
        // the first few bases of an adapter where the read ends: too few to allow for errors
        for (idx, a) in self.adapters.iter().enumerate() {
            let top = (TRIM_MIN_INEXACT - 1).min(n).min(a.seq.len());
            for l in (TRIM_MIN_END_OVERLAP..=top).rev() {
                if seq.ends_with(&a.seq[..l]) {
                    best.take(n - l, idx, &a.seq, seq, false);
                    break;
                }
            }
        }
        let g = seq.iter().rev().take_while(|&&b| b == b'G').count();
        if g >= POLY_G_RUN && n - g < best.cut {
            return Trim { keep: n - g, cut: Some(Cut::PolyG), sure: false };
        }
        Trim { keep: best.cut, sure: best.sure, cut: best.which.map(Cut::Adapters) }
    }

    /// whether `after` (what follows an insert in a read) starts like one of the adapters: at
    /// most ADAPTER_LIKE_DIFF of the bases they share different (looser than a match, for
    /// the error-ridden ends of reads, where a cut is already backed by the mates' overlap)
    pub fn adapter_like(&self, after: &[u8]) -> bool {
        !after.is_empty()
            && self.adapters.iter().any(|a| {
                let len = after.len().min(a.seq.len());
                within(&after[..len], &a.seq[..len], (ADAPTER_LIKE_DIFF * len as f64) as usize)
            })
    }

    pub fn cut_name(&self, cut: &Cut) -> String {
        match cut {
            Cut::PolyG => "poly-G".to_string(),
            Cut::Adapters(idx) => idx
                .iter()
                .map(|&i| self.adapters[i].name.as_str())
                .collect::<Vec<_>>()
                .join("|"),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const R1: &str = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA";
    const NEXTERA: &str = "CTGTCTCTTATACACATCT";
    const INSERT: &[u8] = b"ACGTTGCAAGGCTTACCGATTGCAGGCTAACGTTAGCCATGAGTACCGTTAGACCTGAAC";

    fn trimmer() -> Trimmer {
        let named = |n: &str, s: &str| (n.to_string(), s.to_string());
        Trimmer::new(&[
            named("r1", R1),
            named("nextera", NEXTERA),
            named("me_rc", "ATGTGTATAAGAGACA"),
            named("small_rna", "TGGAATTCTCGGGTGCCAAGG"),
        ])
    }

    #[test]
    fn mismatches_allowed() {
        // within a read: 12 bases are never enough, 16 may have 1 mismatch, 19 may have 2
        assert_eq!(max_mismatches(12, TRIM_CHANCE_WITHIN), None);
        assert_eq!(max_mismatches(13, TRIM_CHANCE_WITHIN), Some(0));
        assert_eq!(max_mismatches(16, TRIM_CHANCE_WITHIN), Some(1));
        assert_eq!(max_mismatches(19, TRIM_CHANCE_WITHIN), Some(2));
        assert_eq!(max_mismatches(33, TRIM_CHANCE_WITHIN), Some(6));
        assert_eq!(max_mismatches(12, TRIM_CHANCE_START), Some(0));
        assert_eq!(max_mismatches(12, TRIM_CHANCE_END), Some(0));
        assert_eq!(max_mismatches(13, TRIM_CHANCE_END), Some(1));
    }

    #[test]
    fn a_stretch_of_an_adapter_in_genome_sequence_is_no_adapter() {
        let t = trimmer();
        // each was cut when one exact 10-base stretch was taken as the adapter (Nov 2026)
        for (stretch, before) in [("AGATCGGAAG", 0), ("ACTCCAGTCA", 23), ("GGTGCCAAGG", 11), ("ATAAGAGACA", 6)] {
            let mut read = INSERT.to_vec();
            read.extend_from_slice(stretch.as_bytes());
            read.extend_from_slice(&INSERT[..40]);
            assert!(read.len() - 40 - 10 > before);
            assert_eq!(t.trim(&read), (read.len(), None), "{stretch}");
        }
    }

    #[test]
    fn adapters_with_errors() {
        let t = trimmer();
        let with = |adapter: &str| [INSERT, adapter.as_bytes()].concat();
        assert_eq!(t.trim(&with(R1)), (INSERT.len(), Some(Cut::Adapters(vec![0]))));
        // 2 errors in 19 bases within the read, and 6 in 33
        assert_eq!(t.trim(&with("CTGTATCTTATACACATAT")).0, INSERT.len());
        let mut six = R1.as_bytes().to_vec();
        for p in [1, 3, 5, 7, 9, 11] {
            six[p] = if six[p] == b'A' { b'C' } else { b'A' };
        }
        assert_eq!(t.trim(&[INSERT, &six].concat()).0, INSERT.len());
        six[13] = b'T';
        assert_eq!(t.trim(&[INSERT, &six].concat()).0, INSERT.len() + 33);
        // 3 in 19: too many
        assert_eq!(t.trim(&with("CTGTATCTTATAAACATAT")).0, INSERT.len() + 19);
        // cut off by the read's end: 1 error in 13 bases, none allowed in 11, 8 exact bases
        // at least
        assert_eq!(t.trim(&with("CTGTCTCTAATAC")).0, INSERT.len());
        assert_eq!(t.trim(&with("CTGTCTCTAAT")).0, INSERT.len() + 11);
        let short = t.trim_detail(&with("CTGTCTCT"));
        assert_eq!((short.keep, short.sure), (INSERT.len(), false));
        assert_eq!(t.trim(&with("CTGTCTC")).0, INSERT.len() + 7);
        assert!(t.trim_detail(&with(R1)).sure);
        let cut_off = t.trim_detail(&with("CTGTCTCTAATAC"));
        assert_eq!((cut_off.keep, cut_off.sure), (INSERT.len(), false));
        // a read starting 21 bases into the adapter is cut from its start, exact matches only
        assert_eq!(t.trim(&[&R1.as_bytes()[21..], INSERT].concat()).0, 0);
        assert_eq!(t.trim(&[b"GAATTCCAGTCA".as_slice(), INSERT].concat()).0, 12 + INSERT.len());
    }

    #[test]
    fn what_follows_an_insert() {
        let t = trimmer();
        assert!(t.adapter_like(b"C"));
        assert!(t.adapter_like(b"CAAACTCATATACACATATCC"));
        assert!(!t.adapter_like(b"GAAGAAATTCGTTAAAAAATCTCATTGTC"));
        assert!(!t.adapter_like(b""));
    }
}
