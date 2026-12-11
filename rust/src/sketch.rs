//! A count-min sketch of how many reads (or pairs) hold each anchor, and on which strand the
//! mates holding it read it, for the counting pass of `bit normalize-reads`: fixed memory
//! whatever the input, filled from many threads at once.
//!
//! Cells of 32 bits: a 16-bit count of the reads (or pairs) holding the anchor (saturating at
//! 65,535) and two 8-bit counts of the mates holding it forward and in reverse (saturating at
//! 255), in blocks of 16 cells, each block one 64-byte cache line, in two lanes of 8. Each
//! anchor has two blocks, picked by remixing its hash, and one cell in each lane of them,
//! picked by further bits: ROWS cells in two memory accesses instead of one per row (blocked
//! count-min). One block for all four would take one access, but anchors sharing a block then
//! share their cells together, and on Zymo Log about 3 times as many counts came out too high,
//! enough to pass more error reads as clean. Each read holding an anchor adds to all its cells
//! in one atomic update each; each of its counts is the smallest over its cells, which can only
//! be too high (when every one of its cells is shared with other anchors), never too low.
//! Cells are atomics raised without locks; as every raise is kept (adds don't depend on each
//! other, unlike conservative update's), the counts come out the same whatever the threads or
//! their timing, and so does what bit normalize-reads keeps.
//!
//! The strand counts live in the anchor's own cells (until Nov 2026 a separate sketch of half
//! the size held two keys per anchor, and so ran at about four times the main sketch's load,
//! which nothing planned for), so they're read with the count at no extra memory access and
//! share its fill. Their saturation at 255 matters only to the strand test (normrun.rs: an
//! anchor seen on one strand in under STRAND_SHARE of the mates holding it, 20 or more, is a
//! systematic error): once the busier strand's count sits at 255, an anchor whose rarer strand
//! is in 26 or more mates can't be flagged, however deep the busier strand really is. Such an
//! error (in 26+ reads on the strand it doesn't belong to) is already a both-strand one, which
//! the test is not for.

use std::sync::atomic::{AtomicU32, Ordering};

pub const ROWS: usize = 4;
const LANE: usize = 8;
const BLOCK: usize = 2 * LANE;
/// bytes per cell
pub const CELL_BYTES: usize = 4;
/// blocks per anchor
const SPREAD: usize = ROWS * LANE / BLOCK;
/// how many anchors ahead add_all() and get_all() prefetch
const AHEAD: usize = 8;
const BLOCK_SEEDS: [u64; SPREAD] = [0x9E3779B97F4A7C15, 0xD6E8FEB86659FD93];
const LANE_SEED: u64 = 0xC2B2AE3D27D4EB4F;

#[repr(align(64))]
struct Block([AtomicU32; BLOCK]);

/// an anchor's counts: reads (or pairs) holding it, and mates holding it forward and in reverse
#[derive(Clone, Copy, Default, PartialEq, Eq, Debug)]
pub struct Cell {
    pub count: u32,
    pub fwd: u32,
    pub rev: u32,
}

#[inline(always)]
fn unpack(v: u32) -> Cell {
    Cell { count: v & 0xFFFF, fwd: (v >> 16) & 0xFF, rev: v >> 24 }
}

#[inline(always)]
fn pack(c: Cell) -> u32 {
    c.count | (c.fwd << 16) | (c.rev << 24)
}

#[inline(always)]
fn mix(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D049BB133111EB);
    x ^ (x >> 31)
}

/// asks Linux to back the sketch with 2 MB pages instead of 4 KB ones, before it's first written
/// (many systems hand them out only when asked: transparent_hugepage set to madvise). Nearly
/// every count is a lookup at a random spot in gigabytes, and with 4 KB pages each one also
/// misses the cache of address translations. A hint: ignored where unsupported.
pub(crate) fn huge_pages(start: usize, len: usize) {
    #[cfg(target_os = "linux")]
    {
        unsafe extern "C" {
            fn madvise(addr: *mut std::ffi::c_void, len: usize, advice: i32) -> i32;
        }
        const MADV_HUGEPAGE: i32 = 14;
        const HUGE: usize = 2 << 20;
        let (a, b) = ((start + HUGE - 1) & !(HUGE - 1), (start + len) & !(HUGE - 1));
        if b > a {
            unsafe { madvise(a as *mut std::ffi::c_void, b - a, MADV_HUGEPAGE) };
        }
    }
    #[cfg(not(target_os = "linux"))]
    let _ = (start, len);
}

pub struct Sketch {
    blocks: Vec<Block>,
}

impl Sketch {
    /// a sketch taking about `bytes` of memory (at least 4,096 cells)
    pub fn new(bytes: usize) -> Self {
        let n = (bytes / (CELL_BYTES * BLOCK)).max(4096 / BLOCK);
        let mut blocks = Vec::with_capacity(n);
        huge_pages(blocks.as_ptr() as usize, n * std::mem::size_of::<Block>());
        blocks.resize_with(n, || Block(std::array::from_fn(|_| AtomicU32::new(0))));
        Sketch { blocks }
    }

    /// `h`'s blocks
    #[inline(always)]
    fn blocks_of(&self, h: u64) -> [&Block; SPREAD] {
        BLOCK_SEEDS.map(|seed| &self.blocks[((mix(h ^ seed) as u128 * self.blocks.len() as u128) >> 64) as usize])
    }

    /// `h`'s cells: one in each lane of its blocks
    #[inline(always)]
    fn cells(&self, h: u64) -> [&AtomicU32; ROWS] {
        let blocks = self.blocks_of(h);
        let x = mix(h ^ LANE_SEED);
        std::array::from_fn(|r| &blocks[r / 2].0[(r % 2) * LANE + ((x >> (4 * r)) as usize & (LANE - 1))])
    }

    /// asks for `h`'s cells to be brought into cache ahead of add() or get() (a hint, so the
    /// misses of the anchors coming up overlap instead of waiting one at a time; nothing on
    /// other CPUs)
    #[inline(always)]
    pub fn prefetch(&self, h: u64) {
        for block in self.blocks_of(h) {
            let p = block as *const Block as *const i8;
            #[cfg(target_arch = "x86_64")]
            unsafe {
                std::arch::x86_64::_mm_prefetch(p, std::arch::x86_64::_MM_HINT_T0)
            };
            #[cfg(target_arch = "aarch64")]
            unsafe {
                std::arch::asm!("prfm pldl1keep, [{0}]", in(reg) p, options(nostack, preserves_flags, readonly))
            };
            #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
            let _ = p;
        }
    }

    /// counts one more read holding each of `hs`, as (hash, strands: bit 0 for a mate holding
    /// it forward, bit 1 for one holding it in reverse); returns how many cells were empty
    /// before (for estimating how many distinct anchors the sketch holds, see fill())
    pub fn add_all(&self, hs: &[(u64, u8)]) -> usize {
        let mut new = 0;
        for (i, &(h, strands)) in hs.iter().enumerate() {
            if let Some(&(next, _)) = hs.get(i + AHEAD) {
                self.prefetch(next);
            }
            new += self.add(h, strands & 1 != 0, strands & 2 != 0);
        }
        new
    }

    /// counts of each of `hs`, into `out`
    pub fn get_all(&self, hs: impl Iterator<Item = u64> + Clone, out: &mut Vec<Cell>) {
        out.clear();
        let mut ahead = hs.clone().skip(AHEAD);
        for h in hs {
            if let Some(next) = ahead.next() {
                self.prefetch(next);
            }
            out.push(self.get(h));
        }
    }

    /// counts one more read holding `h`, and a mate holding it forward (`fwd`) and one in
    /// reverse (`rev`); returns how many of its cells were empty before
    #[inline]
    pub fn add(&self, h: u64, fwd: bool, rev: bool) -> usize {
        let mut new = 0;
        for c in self.cells(h) {
            let was = c.fetch_update(Ordering::Relaxed, Ordering::Relaxed, |v| {
                let old = unpack(v);
                let next = pack(Cell {
                    count: (old.count + 1).min(u16::MAX as u32),
                    fwd: if fwd { (old.fwd + 1).min(u8::MAX as u32) } else { old.fwd },
                    rev: if rev { (old.rev + 1).min(u8::MAX as u32) } else { old.rev },
                });
                (next != v).then_some(next)
            });
            if was == Ok(0) {
                new += 1;
            }
        }
        new
    }

    /// how many reads hold `h`, and how many mates on each strand (each possibly too high,
    /// see above)
    #[inline]
    pub fn get(&self, h: u64) -> Cell {
        let mut out = Cell { count: u32::MAX, fwd: u32::MAX, rev: u32::MAX };
        for c in self.cells(h) {
            let v = unpack(c.load(Ordering::Relaxed));
            out.count = out.count.min(v.count);
            out.fwd = out.fwd.min(v.fwd);
            out.rev = out.rev.min(v.rev);
        }
        out
    }

    pub fn bytes(&self) -> usize {
        self.blocks.len() * BLOCK * CELL_BYTES
    }

    /// how many cells the sketch has
    pub fn cells_total(&self) -> usize {
        self.blocks.len() * BLOCK
    }

    /// share of cells not at zero; past about 85%, counts of rare anchors run high often
    /// enough to matter (a larger sketch, --memory, brings it down). With n distinct anchors
    /// in w cells, about 1 - e^(-ROWS n / w)
    pub fn fill(&self) -> f64 {
        let used = self
            .blocks
            .iter()
            .flat_map(|b| b.0.iter())
            .filter(|c| c.load(Ordering::Relaxed) > 0)
            .count();
        used as f64 / self.cells_total() as f64
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn counts_exactly_when_roomy() {
        let s = Sketch::new(1 << 20);
        for h in 0..1000u64 {
            for i in 0..(h % 7) {
                s.add(h.wrapping_mul(0x9E3779B97F4A7C15), i % 2 == 0, i % 3 == 0);
            }
        }
        for h in 0..1000u64 {
            let n = h % 7;
            let c = s.get(h.wrapping_mul(0x9E3779B97F4A7C15));
            assert_eq!(c.count, n as u32);
            assert_eq!(c.fwd, (0..n).filter(|i| i % 2 == 0).count() as u32);
            assert_eq!(c.rev, (0..n).filter(|i| i % 3 == 0).count() as u32);
        }
    }

    #[test]
    fn never_counts_low_when_crowded() {
        let s = Sketch::new(4096 * CELL_BYTES); // 4,096 cells for 5,000 anchors
        for h in 0..5000u64 {
            for _ in 0..3 {
                s.add(mix(h), true, false);
            }
        }
        assert!((0..5000u64).all(|h| {
            let c = s.get(mix(h));
            c.count >= 3 && c.fwd >= 3
        }));
    }

    #[test]
    fn saturates() {
        let s = Sketch::new(1 << 12);
        for _ in 0..70_000 {
            s.add(42, true, false);
        }
        assert_eq!(s.get(42), Cell { count: u16::MAX as u32, fwd: u8::MAX as u32, rev: 0 });
        // saturated cells take no more adds, but the other strand's count still goes up
        s.add(42, true, true);
        assert_eq!(s.get(42), Cell { count: u16::MAX as u32, fwd: u8::MAX as u32, rev: 1 });
    }

    #[test]
    fn strands_in_the_anchors_own_cells() {
        let s = Sketch::new(1 << 20);
        // a systematic error: 30 mates forward, 2 in reverse; real sequence read both ways
        for i in 0..32 {
            s.add(7, i < 30, i >= 30);
        }
        for _ in 0..20 {
            s.add(8, true, true); // (an anchor both mates of a pair hold)
        }
        assert_eq!(s.get(7), Cell { count: 32, fwd: 30, rev: 2 });
        assert_eq!(s.get(8), Cell { count: 20, fwd: 20, rev: 20 });
        assert_eq!(s.get(9), Cell::default());
    }

    #[test]
    fn new_cells_counted_once() {
        let s = Sketch::new(1 << 20);
        assert_eq!(s.add(1, true, false), ROWS);
        assert_eq!(s.add(1, false, true), 0);
        assert_eq!(s.add_all(&[(2, 1), (3, 2), (2, 3)]), 2 * ROWS);
        let used = (s.fill() * s.cells_total() as f64).round() as usize;
        assert_eq!(used, 3 * ROWS);
    }
}
