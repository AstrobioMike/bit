//! Placing found sequences in reads and counting them (the rules are set out in the
//! docstrings of Matcher and count_in_reads in bit/modules/find_overrep.py).

use crate::edlib;
use crate::kmers::{BATCH, Prog, for_each_kmer, revcomp};
use crate::reads::SeqReader;
use crate::trim::{Cut, Trimmer};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::cell::RefCell;
use std::io;

/// a found sequence's best placement in a read
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Hit {
    pub seq: usize,
    pub start: Option<usize>, // None: the read is within the sequence, or overlaps an end of it
    pub is_rc: bool,
    pub edits: usize,
    // the sequence's bases the read covers: all of them in full, the read's within it, the
    // overlap's at an end
    pub bases: usize,
    pub kind: Kind,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Full,
    Within,
    Overlap,
}

/// bases packed two bits each, 32 to a word, for comparing stretches a word at a time
struct Packed {
    words: Vec<u64>,
    bad: Vec<u64>, // bases that aren't A/C/G/T (uppercase): they match nothing
}

const LOW_BITS: u64 = 0x5555_5555_5555_5555;

impl Packed {
    fn new(seq: &[u8]) -> Self {
        let n = seq.len() / 32 + 2;
        let (mut words, mut bad) = (vec![0u64; n], vec![0u64; n]);
        for (i, &b) in seq.iter().enumerate() {
            let at = 2 * (i % 32);
            match b {
                b'A' => {}
                b'C' => words[i / 32] |= 1 << at,
                b'G' => words[i / 32] |= 2 << at,
                b'T' => words[i / 32] |= 3 << at,
                _ => bad[i / 32] |= 1 << at,
            }
        }
        Packed { words, bad }
    }
}

/// the 32 bases from `pos` on
#[inline]
fn window(v: &[u64], pos: usize) -> u64 {
    let (w, s) = (pos / 32, 2 * (pos % 32));
    if s == 0 {
        v[w]
    } else {
        (v[w] >> s) | (v[w + 1] << (64 - s))
    }
}

/// substitutions between `l` bases of `a` from `ai` and of `b` from `bi`, or None past `max`
#[inline]
fn mismatches(a: &Packed, ai: usize, b: &Packed, bi: usize, l: usize, max: usize) -> Option<usize> {
    let (mut d, mut done) = (0, 0);
    while done < l {
        let x = window(&a.words, ai + done) ^ window(&b.words, bi + done);
        let mut m =
            ((x | (x >> 1)) & LOW_BITS) | window(&a.bad, ai + done) | window(&b.bad, bi + done);
        if l - done < 32 {
            m &= (1u64 << (2 * (l - done))) - 1;
        }
        d += m.count_ones() as usize;
        if d > max {
            return None;
        }
        done += 32;
    }
    Some(d)
}

struct Pattern {
    seq: usize,
    is_rc: bool,
    bases: Vec<u8>,
    packed: Packed,
    edits: usize,
}

// The prefilters: exact stretches a placement can't do without (pigeonhole), looked up in
// tables of which patterns hold them, so they can't cause a miss. Stretches are Q_MIN to
// Q_MAX bases; with too many patterns for a table of Q_MAX-base ones to fit in TABLE_BYTES,
// shorter ones are used (and none, i.e. every pattern tried, if even Q_MIN's can't).
const Q_MIN: usize = 4;
const Q_MAX: usize = 9;
const TABLE_BYTES: usize = 16 << 20;

/// per stretch (its code), which patterns it's in: `words` u64s of pattern bits each
struct Table {
    q: usize,
    bits: Vec<u64>,
}

impl Table {
    fn new(q: usize, words: usize) -> Self {
        Table {
            q,
            bits: vec![0u64; words << (2 * q)],
        }
    }
}

/// the code of the `q` bases of `seq` from `pos`, if they're all A/C/G/T
fn code_at(seq: &[u8], pos: usize, q: usize) -> Option<u64> {
    let mut code = None;
    for_each_kmer(&seq[pos..pos + q], q, |_, fwd, _| code = Some(fwd));
    code
}

/// where each stretch of `q` bases is in the patterns, for finding the end overlaps worth
/// checking: an overlap within its allowed substitutions has a stretch as is, in step
struct Seeds {
    q: usize,
    starts: Vec<u32>, // per stretch (its code), where its places start in `places`
    places: Vec<(u32, u32)>, // (pattern, position in it)
}

impl Seeds {
    fn new(q: usize, patterns: &[Pattern], skip: &[u64]) -> Self {
        let mut starts = vec![0u32; (1 << (2 * q)) + 1];
        let held = |p: usize| skip[p / 64] >> (p % 64) & 1 == 0;
        for (p, pat) in patterns.iter().enumerate() {
            if held(p) {
                for_each_kmer(&pat.bases, q, |_, fwd, _| starts[fwd as usize + 1] += 1);
            }
        }
        for i in 1..starts.len() {
            starts[i] += starts[i - 1];
        }
        let mut next = starts.clone();
        let mut places = vec![(0u32, 0u32); *starts.last().unwrap() as usize];
        for (p, pat) in patterns.iter().enumerate() {
            if held(p) {
                for_each_kmer(&pat.bases, q, |j, fwd, _| {
                    places[next[fwd as usize] as usize] = (p as u32, j as u32);
                    next[fwd as usize] += 1;
                });
            }
        }
        Seeds { q, starts, places }
    }

    fn of(&self, code: u64) -> &[(u32, u32)] {
        &self.places[self.starts[code as usize] as usize..self.starts[code as usize + 1] as usize]
    }
}

/// per thread, for end overlaps: per pattern, the overlap lengths worth checking at the
/// read's end and at its start (a bit each), and the patterns with any
#[derive(Default)]
struct Scratch {
    lengths: Vec<u64>,
    marked: Vec<bool>,
    touched: Vec<u32>,
}

thread_local! {
    static SCRATCH: RefCell<Scratch> = RefCell::new(Scratch::default());
}

pub struct Matcher {
    patterns: Vec<Pattern>,
    lengths: Vec<usize>,
    max_diff: f64,
    min_read_len: usize,
    min_overlap: usize, // 0: no end overlaps
    words: usize,       // u64s to a set of patterns
    always: Vec<u64>,   // patterns the prefilters never rule out (ones with other than A/C/G/T)
    // for a pattern held in full: one of the edits + 1 pieces it's cut into is in the read
    // as is (the start of each piece is what's looked up, per length of those)
    pieces: Vec<Table>,
    piece_free: Vec<u64>, // patterns whose pieces are too short to look up
    // for a read within a pattern, or overlapping an end of one: every stretch of every
    // pattern, per stretch length
    stretches: Vec<Table>,
    // for end overlaps (None: every length of every pattern is checked)
    seeds: Option<Seeds>,
    allowed: Vec<usize>, // substitutions allowed in an overlap, per length
    length_words: usize, // u64s to a set of overlap lengths
}

pub fn allowed_edits(len: usize, max_diff: f64) -> usize {
    (max_diff * len as f64).floor() as usize
}

fn merge(found: &mut Vec<Hit>, hit: Hit) {
    match found.iter_mut().find(|h| h.seq == hit.seq) {
        Some(h) => {
            // fewer edits first
            if hit.edits < h.edits {
                *h = hit;
            }
        }
        None => found.push(hit),
    }
}

impl Matcher {
    /// `groups`, if given, says which sequence each of `seqs` counts as (e.g., the variants
    /// of a degenerate primer all as one); otherwise each is its own
    pub fn new(
        seqs: &[Vec<u8>],
        max_diff: f64,
        min_read_len: usize,
        min_overlap: usize,
        groups: Option<&[usize]>,
    ) -> Self {
        let group = |i: usize| groups.map_or(i, |g| g[i]);
        let n = (0..seqs.len()).map(|i| group(i) + 1).max().unwrap_or(0);
        let mut lengths = vec![usize::MAX; n];
        let mut patterns = Vec::with_capacity(2 * seqs.len());
        for (i, s) in seqs.iter().enumerate() {
            let g = group(i);
            lengths[g] = lengths[g].min(s.len());
            let e = allowed_edits(s.len(), max_diff);
            for (is_rc, bases) in [(false, s.clone()), (true, revcomp(s))] {
                patterns.push(Pattern {
                    seq: g,
                    is_rc,
                    packed: Packed::new(&bases),
                    bases,
                    edits: e,
                });
            }
        }
        let words = patterns.len().div_ceil(64).max(1);
        // the longest stretches a table of fits in TABLE_BYTES
        let q_top = (Q_MIN..=Q_MAX)
            .rev()
            .find(|q| (words << (2 * q)).saturating_mul(8) <= TABLE_BYTES);
        let mut always = vec![0u64; words];
        let mut piece_free = vec![0u64; words];
        let mut pieces: Vec<Table> = Vec::new();
        let mut stretches: Vec<Table> = match q_top {
            Some(top) => (Q_MIN..=top).map(|q| Table::new(q, words)).collect(),
            None => Vec::new(),
        };
        for (p, pat) in patterns.iter().enumerate() {
            let (w, bit) = (p / 64, 1u64 << (p % 64));
            if pat.bases.iter().any(|b| !b"ACGT".contains(b)) {
                always[w] |= bit;
                continue;
            }
            for t in stretches.iter_mut() {
                for_each_kmer(&pat.bases, t.q, |_, fwd, _| {
                    t.bits[fwd as usize * words + w] |= bit
                });
            }
            let piece = pat.bases.len() / (pat.edits + 1);
            let q = match q_top {
                Some(top) if piece >= Q_MIN => piece.min(top),
                _ => {
                    piece_free[w] |= bit;
                    continue;
                }
            };
            let at = match pieces.iter().position(|t| t.q == q) {
                Some(at) => at,
                None => {
                    pieces.push(Table::new(q, words));
                    pieces.len() - 1
                }
            };
            for i in 0..=pat.edits {
                let code = code_at(&pat.bases, i * piece, q).unwrap();
                pieces[at].bits[code as usize * words + w] |= bit;
            }
        }
        // an overlap of any length, with its allowed substitutions
        let longest = seqs.iter().map(|s| s.len()).max().unwrap_or(0);
        let allowed: Vec<usize> = (0..=longest).map(|l| allowed_edits(l, max_diff)).collect();
        let overlap_q = (min_overlap..longest.max(min_overlap + 1))
            .map(|l| l / (allowed_edits(l, max_diff) + 1))
            .min()
            .unwrap_or(0);
        let seeds = (min_overlap > 0 && overlap_q >= Q_MIN)
            .then(|| Seeds::new(overlap_q.min(Q_MAX), &patterns, &always));
        Matcher {
            patterns,
            lengths,
            max_diff,
            min_read_len,
            min_overlap,
            words,
            always,
            pieces,
            piece_free,
            stretches,
            seeds,
            allowed,
            length_words: longest / 64 + 1,
        }
    }

    /// the table of the longest stretches no longer than `q`, if there's one
    fn stretch_table(&self, q: usize) -> Option<&Table> {
        self.stretches.iter().rev().find(|t| t.q <= q)
    }

    /// patterns that could be in `read` in full: ones with a piece in it
    fn full_candidates(&self, read: &[u8]) -> Vec<u64> {
        let mut set: Vec<u64> = self
            .always
            .iter()
            .zip(&self.piece_free)
            .map(|(a, b)| a | b)
            .collect();
        for t in &self.pieces {
            for_each_kmer(read, t.q, |_, fwd, _| {
                let at = fwd as usize * self.words;
                for (s, b) in set.iter_mut().zip(&t.bits[at..at + self.words]) {
                    *s |= b;
                }
            });
        }
        set
    }

    /// patterns `read` could be within, with at most `edits` edits: ones holding one of the
    /// edits + 1 pieces it's cut into (None: any could)
    fn within_candidates(&self, read: &[u8], edits: usize) -> Option<Vec<u64>> {
        let piece = read.len() / (edits + 1);
        let t = self.stretch_table(piece)?;
        let mut set = self.always.clone();
        for i in 0..=edits {
            if let Some(code) = code_at(read, i * piece, t.q) {
                let at = code as usize * self.words;
                for (s, b) in set.iter_mut().zip(&t.bits[at..at + self.words]) {
                    *s |= b;
                }
            }
        }
        Some(set)
    }

    /// the patterns of `set` (all of them for None), in order
    fn each(&self, set: Option<Vec<u64>>, mut f: impl FnMut(&Pattern)) {
        match set {
            None => self.patterns.iter().for_each(f),
            Some(set) => {
                for (w, &m) in set.iter().enumerate() {
                    let mut m = m;
                    while m != 0 {
                        f(&self.patterns[w * 64 + m.trailing_zeros() as usize]);
                        m &= m - 1;
                    }
                }
            }
        }
    }

    /// (substitutions) of the overlap of `l` bases between an end of the read (`n` bases) and
    /// the far end of `pat`, if within what's allowed: the read's end and the pattern's start
    /// (if `at_end`), the read's start and the pattern's end (if `at_start`), the fewer if both
    #[inline]
    fn overlap_of(
        &self,
        read: &Packed,
        n: usize,
        pat: &Pattern,
        l: usize,
        at_end: bool,
        at_start: bool,
    ) -> Option<usize> {
        let e = self.allowed[l];
        let a = if at_end {
            mismatches(read, n - l, &pat.packed, 0, l, e)
        } else {
            None
        };
        let b = if at_start {
            mismatches(read, 0, &pat.packed, pat.bases.len() - l, l, e)
        } else {
            None
        };
        match (a, b) {
            (Some(x), Some(y)) => Some(x.min(y)),
            (x, y) => x.or(y),
        }
    }

    /// (overlap length, substitutions) of the longest overlap, at least min_overlap long and
    /// within its allowed substitutions, between an end of the read (`n` bases) and the far
    /// end of `pat`: the read's end and the pattern's start, or the read's start and the
    /// pattern's end. Shorter than both (a read holding all of the pattern, or within it, is
    /// placed so).
    fn end_overlap(&self, read: &Packed, n: usize, pat: &Pattern) -> Option<(usize, usize)> {
        let top = n.min(pat.bases.len()).saturating_sub(1);
        (self.min_overlap..=top)
            .rev()
            .find_map(|l| self.overlap_of(read, n, pat, l, true, true).map(|d| (l, d)))
    }

    /// The longest end overlap per pattern (as end_overlap), checking only the lengths at
    /// which the read and the pattern have a stretch as is, in step (an overlap within its
    /// allowed substitutions has one: pigeonhole). False if that's not to be had, or would
    /// be more work than checking every length (a read of little but a stretch the patterns
    /// are full of).
    fn seeded_overlaps(
        &self,
        read: &[u8],
        packed: &Packed,
        mut f: impl FnMut(&Pattern, usize, usize),
    ) -> bool {
        let Some(seeds) = &self.seeds else {
            return false;
        };
        let n = read.len();
        let mut places = 0;
        for_each_kmer(read, seeds.q, |_, fwd, _| places += seeds.of(fwd).len());
        if places > 2 * n * self.patterns.len() {
            return false;
        }
        let (words, per) = (self.length_words, 2 * self.length_words);
        SCRATCH.with(|scratch| {
            let sc = &mut *scratch.borrow_mut();
            // (left all zero after each read, so it can be shared between matchers)
            if sc.lengths.len() < per * self.patterns.len() {
                sc.lengths.resize(per * self.patterns.len(), 0);
            }
            if sc.marked.len() < self.patterns.len() {
                sc.marked.resize(self.patterns.len(), false);
            }
            let note = |sc: &mut Scratch, p: usize, side: usize, l: usize| {
                sc.lengths[p * per + side * words + l / 64] |= 1u64 << (l % 64);
                if !sc.marked[p] {
                    sc.marked[p] = true;
                    sc.touched.push(p as u32);
                }
            };
            for_each_kmer(read, seeds.q, |i, fwd, _| {
                for &(p, j) in seeds.of(fwd) {
                    let (p, j) = (p as usize, j as usize);
                    let m = self.patterns[p].bases.len();
                    let top = n.min(m) - 1;
                    // the read's end over the pattern's start, then its start over the pattern's end
                    for (side, l) in [(0, n - i + j), (1, m - j + i)] {
                        if l >= self.min_overlap && l <= top {
                            note(sc, p, side, l);
                        }
                    }
                }
            });
            // (patterns the stretches of which aren't looked up: every length)
            for (w, &set) in self.always.iter().enumerate() {
                let mut set = set;
                while set != 0 {
                    let p = w * 64 + set.trailing_zeros() as usize;
                    set &= set - 1;
                    let top = n.min(self.patterns[p].bases.len()).saturating_sub(1);
                    for l in self.min_overlap..=top {
                        note(sc, p, 0, l);
                        note(sc, p, 1, l);
                    }
                }
            }
            sc.touched.sort_unstable();
            for &p in &sc.touched {
                let p = p as usize;
                let pat = &self.patterns[p];
                let lengths = &mut sc.lengths[p * per..(p + 1) * per];
                'longest: for w in (0..words).rev() {
                    let mut either = lengths[w] | lengths[words + w];
                    while either != 0 {
                        let bit = 63 - either.leading_zeros() as usize;
                        either &= !(1u64 << bit);
                        let (at_end, at_start) = (
                            lengths[w] >> bit & 1 == 1,
                            lengths[words + w] >> bit & 1 == 1,
                        );
                        let l = w * 64 + bit;
                        if let Some(d) = self.overlap_of(packed, n, pat, l, at_end, at_start) {
                            f(pat, l, d);
                            break 'longest;
                        }
                    }
                }
                lengths.fill(0);
                sc.marked[p] = false;
            }
            sc.touched.clear();
        });
        true
    }

    /// the best placement per found sequence (see Matcher.hits in find_overrep.py), from
    /// the prefilters' candidates, or from every pattern if `all`. A read holding any in
    /// full isn't looked at for being within or overlapping others, and one within any not
    /// for overlapping others, since those wouldn't count (and are most of the work).
    pub fn hits(&self, read: &[u8], all: bool) -> Vec<Hit> {
        let n = read.len();
        let mut found: Vec<Hit> = Vec::new();
        let set = (!all).then(|| self.full_candidates(read));
        self.each(set, |pat| {
            if n + pat.edits >= pat.bases.len()
                && let Some((d, start)) = edlib::locate(&pat.bases, read, pat.edits)
            {
                merge(
                    &mut found,
                    Hit {
                        seq: pat.seq,
                        start: Some(start),
                        is_rc: pat.is_rc,
                        edits: d,
                        bases: pat.bases.len(),
                        kind: Kind::Full,
                    },
                );
            }
        });
        if !found.is_empty() {
            return found;
        }
        if n >= self.min_read_len {
            let er = allowed_edits(n, self.max_diff);
            let set = if all {
                None
            } else {
                self.within_candidates(read, er)
            };
            self.each(set, |pat| {
                if n + pat.edits < pat.bases.len()
                    && let Some(d) = edlib::distance(read, &pat.bases, er)
                {
                    merge(
                        &mut found,
                        Hit {
                            seq: pat.seq,
                            start: None,
                            is_rc: pat.is_rc,
                            edits: d,
                            bases: n,
                            kind: Kind::Within,
                        },
                    );
                }
            });
        }
        if found.is_empty() && self.min_overlap > 0 && n > self.min_overlap {
            let packed = Packed::new(read);
            let mut add = |pat: &Pattern, l: usize, d: usize| {
                merge(
                    &mut found,
                    Hit {
                        seq: pat.seq,
                        start: None,
                        is_rc: pat.is_rc,
                        edits: d,
                        bases: l,
                        kind: Kind::Overlap,
                    },
                );
            };
            if all || !self.seeded_overlaps(read, &packed, &mut add) {
                self.each(None, |pat| {
                    if let Some((l, d)) = self.end_overlap(&packed, n, pat) {
                        add(pat, l, d);
                    }
                });
            }
            // a read only overlapping ends counts for the longest overlap
            if let Some(most) = found.iter().map(|h| h.bases).max() {
                found.retain(|h| h.bases == most);
            }
        }
        if found.len() > 1 {
            // and one only within (or overlapping) found sequences counts for the shortest
            let shortest = found.iter().map(|h| self.lengths[h.seq]).min().unwrap();
            found.retain(|h| self.lengths[h.seq] == shortest);
        }
        found
    }
}

#[derive(Default)]
pub struct Tally {
    pub reads: u64,
    pub reads_with: Vec<u64>,
    pub full: Vec<u64>,
    pub rc: Vec<u64>,
    pub edits: Vec<FxHashMap<usize, u64>>,
    pub starts: Vec<FxHashMap<usize, u64>>,
    pub bases: Vec<FxHashMap<usize, u64>>,
    pub adapters: FxHashMap<String, u64>,
    pub adapter_only: u64,
    pub explained: u64,
}

impl Tally {
    fn new(n: usize) -> Self {
        Tally {
            reads_with: vec![0; n],
            full: vec![0; n],
            rc: vec![0; n],
            edits: vec![FxHashMap::default(); n],
            starts: vec![FxHashMap::default(); n],
            bases: vec![FxHashMap::default(); n],
            ..Default::default()
        }
    }
}

#[derive(Default)]
pub struct PairTally {
    pub pairs: u64,
    pub pairs_with: Vec<u64>, // either read holds it
    pub pairs_both: Vec<u64>, // both reads hold it
    pub explained: u64,
    pub explained_both: u64,
    pub adapter_only: u64,
}

fn bad(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.to_string())
}

struct CountState {
    tallies: Vec<Tally>,
    pairs: PairTally,
    hits: FxHashMap<Vec<u8>, Vec<Hit>>, // trimmed read -> its hits (only a cache)
    names: FxHashMap<Cut, String>,
}

fn read_batches(readers: &mut [SeqReader]) -> io::Result<Vec<Vec<Vec<u8>>>> {
    readers.iter_mut().map(|r| r.batch(BATCH)).collect()
}

/// tallies one batch of reads per file (read pairs in step, for two)
fn tally_batches(
    batches: &[Vec<Vec<u8>>],
    st: &mut CountState,
    matcher: &Matcher,
    trimmer: &Trimmer,
    min_insert_len: usize,
) {
    let mut per_mate: Vec<Vec<(Vec<usize>, bool)>> = Vec::new();
    for (fi, batch) in batches.iter().enumerate() {
        // trimming, then placing each distinct trimmed read not seen before, in parallel
        let looked: Vec<(Vec<u8>, Option<Cut>)> = batch
            .par_iter()
            .map(|read| {
                let (keep, cut) = trimmer.trim(read);
                (read[..keep].to_vec(), cut)
            })
            .collect();
        let mut todo: Vec<&Vec<u8>> = looked
            .iter()
            .map(|(t, _)| t)
            .filter(|t| !st.hits.contains_key(*t))
            .collect();
        todo.sort_unstable();
        todo.dedup();
        let placed: Vec<(Vec<u8>, Vec<Hit>)> = todo
            .par_iter()
            .map(|t| ((*t).clone(), matcher.hits(t, false)))
            .collect();
        st.hits.extend(placed);

        let t = &mut st.tallies[fi];
        let mut results = Vec::with_capacity(batch.len());
        for (trimmed, cut) in &looked {
            let found = &st.hits[trimmed];
            t.reads += 1;
            if let Some(c) = cut {
                let name = st
                    .names
                    .entry(c.clone())
                    .or_insert_with(|| trimmer.cut_name(c))
                    .clone();
                *t.adapters.entry(name).or_insert(0) += 1;
            }
            let short = cut.is_some() && trimmed.len() < min_insert_len;
            if short {
                t.adapter_only += 1;
            }
            for h in found {
                t.reads_with[h.seq] += 1;
                *t.edits[h.seq].entry(h.edits).or_insert(0) += 1;
                *t.bases[h.seq].entry(h.bases).or_insert(0) += 1;
                if let Some(s) = h.start {
                    t.full[h.seq] += 1;
                    *t.starts[h.seq].entry(s).or_insert(0) += 1;
                }
                if h.is_rc {
                    t.rc[h.seq] += 1;
                }
            }
            if !found.is_empty() {
                t.explained += 1;
            }
            results.push((found.iter().map(|h| h.seq).collect(), short));
        }
        per_mate.push(results);
    }
    // bounding memory on diverse libraries (it's only a cache)
    if st.hits.len() > 2_000_000 {
        st.hits.clear();
    }
    if per_mate.len() == 2 {
        let pairs = &mut st.pairs;
        for ((a, sa), (b, sb)) in per_mate[0].iter().zip(&per_mate[1]) {
            pairs.pairs += 1;
            let mut either: Vec<usize> = a.iter().chain(b).copied().collect();
            either.sort_unstable();
            either.dedup();
            for i in &either {
                pairs.pairs_with[*i] += 1;
                if a.contains(i) && b.contains(i) {
                    pairs.pairs_both[*i] += 1;
                }
            }
            if !either.is_empty() {
                pairs.explained += 1;
            }
            if !a.is_empty() && !b.is_empty() {
                pairs.explained_both += 1;
            }
            if *sa && *sb {
                pairs.adapter_only += 1;
            }
        }
    }
}

/// counts the found sequences in reads (one file, or two for pairs); the next batch is read
/// while the current one is tallied
pub fn count_in_reads(
    paths: &[String],
    matcher: &Matcher,
    trimmer: &Trimmer,
    min_insert_len: usize,
    progress: Prog,
) -> io::Result<(Vec<Tally>, Option<PairTally>)> {
    let n = matcher.lengths.len();
    let mut st = CountState {
        tallies: paths.iter().map(|_| Tally::new(n)).collect(),
        pairs: PairTally {
            pairs_with: vec![0; n],
            pairs_both: vec![0; n],
            ..Default::default()
        },
        hits: FxHashMap::default(),
        names: FxHashMap::default(),
    };
    let mut readers = paths
        .iter()
        .map(|p| SeqReader::open(p, progress.cloned()))
        .collect::<io::Result<Vec<_>>>()?;
    let mut cur = read_batches(&mut readers)?;
    while !cur.iter().all(|b| b.is_empty()) {
        if cur.len() == 2 && cur[0].len() != cur[1].len() {
            return Err(bad("The read files don't have the same number of reads."));
        }
        let (next, ()) = rayon::join(
            || read_batches(&mut readers),
            || tally_batches(&cur, &mut st, matcher, trimmer, min_insert_len),
        );
        cur = next?;
    }
    Ok((st.tallies, (paths.len() == 2).then_some(st.pairs)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn packed_mismatches_are_the_bases_that_differ() {
        // a simple generator, so the test needs nothing else
        let mut x = 88172645463325252u64;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for _ in 0..300 {
            let len = 1 + (next() % 200) as usize;
            let a: Vec<u8> = (0..len).map(|_| b"ACGTN"[(next() % 5) as usize]).collect();
            let b: Vec<u8> = a
                .iter()
                .map(|&c| {
                    if next() % 4 == 0 {
                        b"ACGT"[(next() % 4) as usize]
                    } else {
                        c
                    }
                })
                .collect();
            let (pa, pb) = (Packed::new(&a), Packed::new(&b));
            let (ai, bi) = (
                (next() % len as u64) as usize,
                (next() % len as u64) as usize,
            );
            let l = (next() % (len - ai.max(bi)) as u64) as usize + 1;
            // an N matches nothing, itself included
            let naive = (0..l)
                .filter(|&i| a[ai + i] != b[bi + i] || a[ai + i] == b'N')
                .count();
            assert_eq!(mismatches(&pa, ai, &pb, bi, l, usize::MAX), Some(naive));
            if naive > 0 {
                assert_eq!(mismatches(&pa, ai, &pb, bi, l, naive - 1), None);
            }
        }
    }
}
