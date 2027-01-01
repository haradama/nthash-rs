//! **Canonical (w, k)-minimizers** over a DNA sequence.
//!
//! A *minimizer* of a window of `w` consecutive k-mers is the k-mer with the
//! smallest hash in that window (winnowing, Schleimer et al. 2003 / Roberts
//! et al. 2004). Minimizers are the backbone of modern sequence sketching,
//! read mapping (minimap2), and assembly — they subsample k-mers while
//! guaranteeing that any two sequences sharing a long enough exact match also
//! share a minimizer.
//!
//! This implementation rides on the crate's canonical [`NtHash`](crate::kmer),
//! so minimizers are **strand-independent** by construction: a sequence and its
//! reverse complement yield the same multiset of minimizer hashes. Selection is
//! O(1) amortised per k-mer via block minima, and the iterator itself
//! allocates nothing per item.
//!
//! Windows never span an ambiguous base: when [`NtHash`](crate::kmer) skips an
//! `N`-containing k-mer, the sliding window resets, exactly as read mappers do.
//!
//! ```
//! use nthash_rs::MinimizerBuilder;
//! # fn main() -> nthash_rs::Result<()> {
//! for m in MinimizerBuilder::new(b"ACGTACGTACGTACGT").k(4).w(3).finish()? {
//!     println!("minimizer at {}: {:#x}", m.pos, m.hash);
//! }
//! # Ok(()) }
//! ```

use std::hint::select_unpredictable;

use crate::{
    kmer::{NtHashBuilder, NtHashCanonicalIter},
    NtHashError, Result,
};

/// A selected minimizer: the canonical hash and the start position of the
/// k-mer that produced it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Minimizer {
    /// Start index of the minimizer k-mer in the sequence.
    pub pos: usize,
    /// Canonical (strand-independent) hash of the k-mer.
    pub hash: u64,
}

/// Configure a canonical (w, k)-minimizer scan.
pub struct MinimizerBuilder<'a> {
    seq: &'a [u8],
    k: u16,
    w: usize,
}

impl<'a> MinimizerBuilder<'a> {
    /// Begin building over `seq`.
    pub fn new(seq: &'a [u8]) -> Self {
        Self { seq, k: 0, w: 1 }
    }

    /// Set the k-mer length (`> 0`).
    pub fn k(mut self, k: u16) -> Self {
        self.k = k;
        self
    }

    /// Set the window length in k-mers (`> 0`). `w == 1` selects every k-mer.
    pub fn w(mut self, w: usize) -> Self {
        self.w = w;
        self
    }

    /// Finalize into an iterator over [`Minimizer`]s.
    ///
    /// # Errors
    /// Returns [`NtHashError::InvalidK`] if `k == 0`, [`NtHashError::InvalidW`]
    /// if `w == 0`, or [`NtHashError::SequenceTooShort`] if `seq.len() < k`.
    pub fn finish(self) -> Result<Minimizers<'a>> {
        if self.w == 0 {
            return Err(NtHashError::InvalidW);
        }
        // One canonical hash per k-mer, with `N`-containing k-mers skipped.
        let hashes = NtHashBuilder::new(self.seq)
            .k(self.k)
            .num_hashes(0)
            .finish()?
            .canonical();
        let num_kmers = self.seq.len() - self.k as usize + 1;
        // Empty scans and w=1 need no window storage.
        let width = if self.w > num_kmers { 0 } else { self.w };
        Ok(Minimizers {
            hashes,
            window: BlockWindow::new(width),
        })
    }
}

/// Each window of width w consists of a suffix of the preceding block of
/// w hashes and a prefix of the current block. As each prefix grows, the
/// slots holding expired suffix minima are reused for the new raw hashes.
struct BlockWindow {
    width: usize,
    buf: Box<[Minimizer]>,
    filled: usize,
    full: bool,
    prefix: Minimizer,
    next_pos: usize,
    last_emitted: usize,
}

impl BlockWindow {
    fn new(width: usize) -> Self {
        let empty = Minimizer { pos: 0, hash: 0 };
        Self {
            width,
            buf: vec![empty; if width > 1 { width } else { 0 }].into_boxed_slice(),
            filled: 0,
            full: false,
            prefix: empty,
            next_pos: 0,
            last_emitted: usize::MAX,
        }
    }

    #[inline(always)]
    fn push(&mut self, pos: usize, hash: u64) -> Option<Minimizer> {
        if pos != self.next_pos {
            // No window may cross an ambiguous base. Ignore old suffixes
            // until a full block of consecutive k-mers has been seen.
            self.filled = 0;
            self.full = false;
        }
        self.next_pos = pos + 1;
        let current = Minimizer { pos, hash };
        let i = self.filled;
        self.buf[i] = current;
        self.prefix =
            select_unpredictable((i == 0) | (hash < self.prefix.hash), current, self.prefix);
        self.filled += 1;
        let mut best = self.prefix;
        if self.filled == self.width {
            // Turn this block into suffix minima for the next block.
            // Scan right to left, preferring the earlier position on ties.
            let mut suffix = current;
            // The next window already excludes slot zero.
            for item in self.buf[1..i].iter_mut().rev() {
                suffix = select_unpredictable(item.hash <= suffix.hash, *item, suffix);
                *item = suffix;
            }
            self.filled = 0;
            self.full = true;
        } else if self.full {
            let suffix = self.buf[self.filled];
            best = select_unpredictable(suffix.hash <= best.hash, suffix, best);
        } else {
            return None;
        }
        if best.pos == self.last_emitted {
            return None;
        }
        self.last_emitted = best.pos;
        Some(best)
    }
}

/// Iterator yielding canonical minimizers, deduplicated by position.
///
/// Each item is a small `Copy` value, so iteration allocates nothing.
pub struct Minimizers<'a> {
    hashes: NtHashCanonicalIter<'a>,
    window: BlockWindow,
}

impl Minimizers<'_> {
    /// Drive the scan to completion, using the bulk canonical hash traversal.
    /// Equivalent to `for m in self { f(m) }`.
    #[inline]
    pub fn for_each<F: FnMut(Minimizer)>(self, mut f: F) {
        self.fold((), |(), m| f(m));
    }
}

impl Iterator for Minimizers<'_> {
    type Item = Minimizer;

    #[inline]
    fn fold<B, F: FnMut(B, Minimizer) -> B>(self, init: B, mut f: F) -> B {
        let mut window = self.window;
        match window.width {
            0 => init,
            1 => self
                .hashes
                .fold(init, |acc, (pos, hash)| f(acc, Minimizer { pos, hash })),
            _ => self
                .hashes
                .fold(init, |acc, (pos, hash)| match window.push(pos, hash) {
                    Some(m) => f(acc, m),
                    None => acc,
                }),
        }
    }

    #[inline]
    fn next(&mut self) -> Option<Minimizer> {
        match self.window.width {
            0 => None,
            1 => self
                .hashes
                .next()
                .map(|(pos, hash)| Minimizer { pos, hash }),
            _ => self
                .hashes
                .by_ref()
                .find_map(|(pos, hash)| self.window.push(pos, hash)),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::NtHashBuilder;

    #[test]
    fn w_one_selects_every_kmer() {
        let seq = b"ACGTACGTAC";
        let k = 4u16;
        let mins: Vec<(usize, u64)> = MinimizerBuilder::new(seq)
            .k(k)
            .w(1)
            .finish()
            .unwrap()
            .map(|m| (m.pos, m.hash))
            .collect();
        let all: Vec<(usize, u64)> = NtHashBuilder::new(seq)
            .k(k)
            .num_hashes(1)
            .finish()
            .unwrap()
            .map(|(p, h)| (p, h[0]))
            .collect();
        assert_eq!(mins, all, "w=1 must select every k-mer");
    }

    #[test]
    fn each_minimizer_is_the_window_minimum() {
        let seq = b"TACGGATCCGATTACGA";
        let (k, w) = (5u16, 4usize);
        let hashes: Vec<u64> = NtHashBuilder::new(seq)
            .k(k)
            .num_hashes(1)
            .finish()
            .unwrap()
            .map(|(_, h)| h[0])
            .collect();
        // Leftmost minimum of every window of `w` consecutive k-mers, deduplicated.
        let mut expected: Vec<(usize, u64)> = Vec::new();
        for (start, win) in hashes.windows(w).enumerate() {
            let min = *win.iter().min().unwrap();
            let off = win.iter().position(|&h| h == min).unwrap();
            if expected.last() != Some(&(start + off, min)) {
                expected.push((start + off, min));
            }
        }
        let got: Vec<(usize, u64)> = MinimizerBuilder::new(seq)
            .k(k)
            .w(w)
            .finish()
            .unwrap()
            .map(|m| (m.pos, m.hash))
            .collect();
        assert_eq!(got, expected);
    }

    /// A window far larger than the sequence must neither overflow nor try to
    /// allocate `w` slots; with fewer than `w` k-mers nothing is selected.
    #[test]
    fn oversized_window_is_harmless() {
        for w in [usize::MAX, usize::MAX - 1, 1 << 45] {
            let n = MinimizerBuilder::new(b"ACGTACGTACGT")
                .k(4)
                .w(w)
                .finish()
                .unwrap()
                .count();
            assert_eq!(n, 0, "w={w}");
        }
    }

    /// A gap restarts the window: no minimizer is chosen across an `N`, and
    /// the iterator and `fold` agree on both sides of it.
    #[test]
    fn gap_resets_the_window() {
        let seq = b"TACGGATCCGATNACGATTGCAAGTC";
        let (k, w) = (4u16, 3usize);
        let mut expected: Vec<(usize, u64)> = Vec::new();
        let (mut base, mut skip) = (0, 0);
        for run in seq.split(|&b| b == b'N') {
            let hashes: Vec<u64> = NtHashBuilder::new(run)
                .k(k)
                .finish()
                .unwrap()
                .canonical()
                .map(|(_, h)| h)
                .collect();
            for (start, win) in hashes.windows(w).enumerate() {
                let min = *win.iter().min().unwrap();
                let off = win.iter().position(|&h| h == min).unwrap();
                if expected[skip..].last() != Some(&(base + start + off, min)) {
                    expected.push((base + start + off, min));
                }
            }
            base += run.len() + 1;
            skip = expected.len();
        }
        let scan = || MinimizerBuilder::new(seq).k(k).w(w).finish().unwrap();
        let iterated: Vec<(usize, u64)> = scan().map(|m| (m.pos, m.hash)).collect();
        assert_eq!(iterated, expected);
        let folded = scan().fold(Vec::new(), |mut acc, m| {
            acc.push((m.pos, m.hash));
            acc
        });
        assert_eq!(folded, expected);
        assert!(
            expected.iter().any(|&(pos, _)| pos > 12),
            "no run after the gap"
        );
    }

    #[test]
    fn zero_window_errors() {
        assert_eq!(
            MinimizerBuilder::new(b"ACGT").k(2).w(0).finish().err(),
            Some(NtHashError::InvalidW)
        );
    }
}
