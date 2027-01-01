//! **Streaming (“blind”) ntHash** for *contiguous* k‑mers.
//!
//! Unlike [`kmer::NtHash`](crate::kmer), which owns an entire DNA string and
//! skips windows containing  'N', **`BlindNtHash` works on a pre‑cleaned input
//! where every window of length *k* is known to be valid**.  
//!
//! The hasher maintains an *exact* k‑base sliding window in a small ring
//! buffer and lets the caller **feed the next / previous character** to move
//! the window forward or backward. [`BlindNtHash::roll_many`] feeds a whole
//! chunk instead and can hash a long clean chunk in SIMD lanes (AVX-512F, AVX2
//! or little-endian AArch64 NEON, detected at run time).
//!
//! Heavy bit‑twiddling is delegated to the `tables` (split‑rotate) and
//! `constants` (lookup tables) modules, plus `util::extend_hashes` for
//! generating extra hash values per window.
//!
//! A Rust‑idiomatic **builder + iterator** facade
//! (`BlindNtHashBuilder` / `BlindNtHashIter`) is included for ergonomic
//! streaming over an already‑sanitised sequence. Its `for_each_canonical`,
//! `for_each_hash` and `canonical().fold(...)` use the same kernels.

use std::collections::VecDeque;

use crate::{
    constants::{ASCII_SIZE, CP_OFF, SEED_TAB},
    kmer::{base_forward_hash, base_reverse_hash, base_run_len, MIN_SIMD_STEPS},
    tables::{build_srol_k, srol, sror},
    util::{canonical, extend_canonical, extend_hashes},
    NtHashError, ReadHasher, Result,
};

/// Rolling hash over a *fixed‑width* window that the caller rolls manually.
///
/// The window is stored in a `VecDeque<u8>`:
/// - `roll()` removes the **front** base and pushes a new base at the **back**.
/// - `roll_back()` does the opposite.
/// - `peek()` / `peek_back()` write the hashes of the next / previous window
///   to the buffer returned by `hashes()` **without** moving the window.
///
/// The position is signed because the caller may `roll_back` past the point
/// where the hasher was created.
pub struct BlindNtHash {
    window: VecDeque<u8>,
    k: u16,
    pos: isize,
    fwd_hash: u64,
    rev_hash: u64,
    hashes: Vec<u64>,
    /// Precomputed `srol_table(c, k)` for every byte value `c`. Unlike
    /// [`NtHash`](crate::kmer), the blind variant does not gate out `N`, so it
    /// needs the full byte-indexed table (where `N` maps to `0`) rather than
    /// the base-code-indexed `RollConsts` (which would fold `N` onto `G`).
    srol_k: Box<[u64; ASCII_SIZE]>,
}

impl BlindNtHash {
    /// Create a new `BlindNtHash` whose initial window is `seq[pos..pos+k]`.
    ///
    /// The caller must guarantee that the slice contains **no ambiguous bases
    /// ('N')** – the blind variant will not skip over invalid windows.
    ///
    /// # Errors
    ///
    /// Returns if `k == 0`, `seq.len() < k`, or `pos` too large.
    pub fn new(seq: &[u8], k: u16, num_hashes: u8, pos: usize) -> Result<Self> {
        if k == 0 {
            return Err(NtHashError::InvalidK);
        }
        let len = seq.len();
        let k_usz = k as usize;

        // Guard before `len - k_usz` below, which would otherwise underflow.
        if len < k_usz {
            return Err(NtHashError::SequenceTooShort { seq_len: len, k });
        }

        if pos > len - k_usz {
            return Err(NtHashError::PositionOutOfRange { pos, seq_len: len });
        }

        let slice = &seq[pos..pos + k_usz];
        let mut window = VecDeque::with_capacity(k_usz);
        window.extend(slice.iter().copied());

        let fwd_hash = base_forward_hash(slice, k);
        let rev_hash = base_reverse_hash(slice, k);

        let mut hashes = vec![0; num_hashes as usize];
        extend_hashes(fwd_hash, rev_hash, k as u32, &mut hashes);

        Ok(Self {
            window,
            k,
            // A slice index always fits in `isize`.
            pos: pos as isize,
            fwd_hash,
            rev_hash,
            hashes,
            srol_k: build_srol_k(k),
        })
    }

    /// Slide the window forward by one base, feeding `char_in` at the back.
    ///
    /// Always returns `true`: the blind variant never rejects a base. The
    /// return value exists for parity with [`NtHash::roll`](crate::NtHash::roll).
    pub fn roll(&mut self, char_in: u8) -> bool {
        let char_out = self
            .window
            .pop_front()
            .expect("window length is always k > 0");
        self.window.push_back(char_in);

        self.fwd_hash = next_forward_hash(&self.srol_k, self.fwd_hash, char_out, char_in);
        self.rev_hash = next_reverse_hash(&self.srol_k, self.rev_hash, char_out, char_in);
        extend_hashes(
            self.fwd_hash,
            self.rev_hash,
            self.k as u32,
            &mut self.hashes,
        );
        self.pos += 1;
        true
    }

    /// Feed a chunk, calling `emit(position, hashes)` once per incoming byte.
    /// The current window is excluded, just as in a loop of [`roll`](Self::roll)
    /// calls. An empty chunk leaves the hasher untouched.
    ///
    /// Long clean chunks can use SIMD once the previous window has slid out.
    /// Subsequent rolls, backward rolls and peeks use the final window.
    ///
    /// ```
    /// # use nthash_rs::BlindNtHash;
    /// let mut h = BlindNtHash::new(b"ACGT", 4, 1, 0)?;
    /// let mut positions = Vec::new();
    /// h.roll_many(b"TGCA", |pos, _| positions.push(pos));
    /// assert_eq!(positions, [1, 2, 3, 4]);
    /// # Ok::<(), nthash_rs::NtHashError>(())
    /// ```
    pub fn roll_many(&mut self, incoming: &[u8], mut emit: impl FnMut(isize, &[u64])) {
        let k = self.k as usize;
        let mut tail = incoming;
        if incoming.len() >= k + MIN_SIMD_STEPS && ReadHasher::supports_long_run(self.k) {
            // The first k rolls bridge the ring buffer and the new slice.
            for &byte in &incoming[..k] {
                self.roll(byte);
                emit(self.pos, &self.hashes);
            }
            tail = &incoming[k..];
            if self.can_restart(incoming) {
                let pos = self.pos;
                let batch = ReadHasher::new(self.k).expect("validated k");
                batch
                    .hash_reads(&[&incoming[1..]], |_, i, hash| {
                        extend_canonical(hash, k as u32, &mut self.hashes);
                        emit(pos + 1 + i as isize, &self.hashes);
                    })
                    .expect("chunk contains a full window");
                let last = &incoming[tail.len()..];
                self.window.clear();
                self.window.extend(last.iter().copied());
                self.fwd_hash = base_forward_hash(last, self.k);
                self.rev_hash = base_reverse_hash(last, self.k);
                self.pos += tail.len() as isize;
                return;
            }
        }
        for &byte in tail {
            self.roll(byte);
            emit(self.pos, &self.hashes);
        }
    }

    // The blind roll accepts arbitrary bytes. Even when the remaining slice
    // is clean, an earlier non-base can affect the current rolling state.
    // Restart lanes only when both strands agree with a fresh initialization.
    fn can_restart(&self, seq: &[u8]) -> bool {
        base_run_len(seq) == seq.len()
            && self.fwd_hash == base_forward_hash(seq, self.k)
            && self.rev_hash == base_reverse_hash(seq, self.k)
    }

    /// Slide the window backward by one base, feeding `char_in` at the front.
    /// Always returns `true` (see [`roll`](Self::roll)).
    pub fn roll_back(&mut self, char_in: u8) -> bool {
        debug_assert_eq!(self.window.len(), self.k as usize);
        let char_out = self
            .window
            .pop_back()
            .expect("window length is always k > 0");
        self.window.push_front(char_in);

        self.fwd_hash = prev_forward_hash(&self.srol_k, self.fwd_hash, char_out, char_in);
        self.rev_hash = prev_reverse_hash(&self.srol_k, self.rev_hash, char_out, char_in);
        extend_hashes(
            self.fwd_hash,
            self.rev_hash,
            self.k as u32,
            &mut self.hashes,
        );
        self.pos -= 1;
        true
    }

    /// Write the hashes of the **next** window (as if `char_in` were rolled in)
    /// to the buffer returned by [`hashes`](Self::hashes), without moving the
    /// window.
    pub fn peek(&mut self, char_in: u8) {
        let char_out = *self.window.front().unwrap();
        let fwd = next_forward_hash(&self.srol_k, self.fwd_hash, char_out, char_in);
        let rev = next_reverse_hash(&self.srol_k, self.rev_hash, char_out, char_in);
        extend_hashes(fwd, rev, self.k as u32, &mut self.hashes);
    }

    /// Backward counterpart of [`peek`](Self::peek).
    pub fn peek_back(&mut self, char_in: u8) {
        let char_out = *self.window.back().unwrap();
        let fwd = prev_forward_hash(&self.srol_k, self.fwd_hash, char_out, char_in);
        let rev = prev_reverse_hash(&self.srol_k, self.rev_hash, char_out, char_in);
        extend_hashes(fwd, rev, self.k as u32, &mut self.hashes);
    }

    #[inline(always)]
    pub fn hashes(&self) -> &[u64] {
        &self.hashes
    }

    #[inline(always)]
    pub fn pos(&self) -> isize {
        self.pos
    }

    #[inline(always)]
    pub fn forward_hash(&self) -> u64 {
        self.fwd_hash
    }

    #[inline(always)]
    pub fn reverse_hash(&self) -> u64 {
        self.rev_hash
    }
}

#[inline(always)]
fn next_forward_hash(srol_k: &[u64; ASCII_SIZE], prev: u64, char_out: u8, char_in: u8) -> u64 {
    srol(prev) ^ SEED_TAB[char_in as usize] ^ srol_k[char_out as usize]
}

#[inline(always)]
fn prev_forward_hash(srol_k: &[u64; ASCII_SIZE], prev: u64, char_out: u8, char_in: u8) -> u64 {
    sror(prev ^ srol_k[char_in as usize] ^ SEED_TAB[char_out as usize])
}

#[inline(always)]
fn next_reverse_hash(srol_k: &[u64; ASCII_SIZE], prev: u64, char_out: u8, char_in: u8) -> u64 {
    sror(prev ^ srol_k[(char_in & CP_OFF) as usize] ^ SEED_TAB[(char_out & CP_OFF) as usize])
}

#[inline(always)]
fn prev_reverse_hash(srol_k: &[u64; ASCII_SIZE], prev: u64, char_out: u8, char_in: u8) -> u64 {
    srol(prev) ^ SEED_TAB[(char_in & CP_OFF) as usize] ^ srol_k[(char_out & CP_OFF) as usize]
}

pub struct BlindNtHashBuilder<'a> {
    seq: &'a [u8],
    k: u16,
    num_hashes: u8,
    start_pos: usize,
}

impl<'a> BlindNtHashBuilder<'a> {
    pub fn new(seq: &'a [u8]) -> Self {
        Self {
            seq,
            k: 0,
            num_hashes: 1,
            start_pos: 0,
        }
    }

    pub fn k(mut self, k: u16) -> Self {
        self.k = k;
        self
    }

    pub fn num_hashes(mut self, m: u8) -> Self {
        self.num_hashes = m;
        self
    }

    pub fn pos(mut self, pos: usize) -> Self {
        self.start_pos = pos;
        self
    }

    pub fn finish(self) -> Result<BlindNtHashIter<'a>> {
        let hasher = BlindNtHash::new(self.seq, self.k, self.num_hashes, self.start_pos)?;
        let end = self.seq.len() - self.k as usize;
        Ok(BlindNtHashIter {
            seq: self.seq,
            end,
            hasher,
            first: true,
        })
    }
}

pub struct BlindNtHashIter<'a> {
    seq: &'a [u8],
    end: usize,
    hasher: BlindNtHash,
    first: bool,
}

impl<'a> BlindNtHashIter<'a> {
    /// Turn this into an iterator over `(pos, canonical_hash)` — one `u64` per
    /// window and **no allocation**, unlike the `Vec`-yielding [`Iterator`]
    /// impl. It is the iterator-shaped counterpart of
    /// [`for_each_canonical`](Self::for_each_canonical) and likewise yields
    /// exactly one hash per window regardless of `num_hashes`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use nthash_rs::BlindNtHashBuilder;
    /// # fn main() -> nthash_rs::Result<()> {
    /// let n = BlindNtHashBuilder::new(b"ACGTACGTAC").k(4).finish()?
    ///     .canonical()
    ///     .count();
    /// assert_eq!(n, 7);
    /// # Ok(()) }
    /// ```
    #[inline]
    pub fn canonical(self) -> BlindNtHashCanonicalIter<'a> {
        BlindNtHashCanonicalIter { inner: self }
    }

    /// Drive the hasher to completion, invoking `f(pos, &hashes)` for each
    /// window **without allocating**.
    ///
    /// The [`Iterator`] impl yields an owned `Vec<u64>` per window (one heap
    /// allocation each); this method lends the internal buffer to `f` instead,
    /// so the traversal allocates nothing. See
    /// [`NtHashIter::for_each_hash`](crate::kmer::NtHashIter::for_each_hash).
    #[inline]
    pub fn for_each_hash<F: FnMut(usize, &[u64])>(mut self, mut f: F) {
        let k = self.hasher.k as u32;
        let mut hashes = std::mem::take(&mut self.hasher.hashes);
        self.for_each_canonical(|pos, hash| {
            extend_canonical(hash, k, &mut hashes);
            f(pos, &hashes);
        });
    }

    /// Emit one canonical hash per remaining window. Long clean slices can use
    /// SIMD. The scalar path reads both bases directly from the input, keeping
    /// the original blind rolling semantics even for ambiguous bytes.
    #[inline]
    pub fn for_each_canonical<F: FnMut(usize, u64)>(self, mut f: F) {
        let h = &self.hasher;
        let pos = h.pos as usize;
        let k = h.k as usize;
        let seq = &self.seq[pos..];
        if self.end - pos >= MIN_SIMD_STEPS
            && ReadHasher::supports_long_run(h.k)
            && h.can_restart(seq)
        {
            let start = pos + usize::from(!self.first);
            let batch = ReadHasher::new(h.k).expect("validated k");
            batch
                .hash_reads(&[&self.seq[start..]], |_, i, hash| f(start + i, hash))
                .expect("remaining sequence contains a full window");
            return;
        }
        let (mut fw, mut rv) = (h.fwd_hash, h.rev_hash);
        if self.first {
            f(pos, canonical(fw, rv));
        }
        for (i, (&out, &inc)) in seq.iter().zip(&seq[k..]).enumerate() {
            fw = next_forward_hash(&h.srol_k, fw, out, inc);
            rv = next_reverse_hash(&h.srol_k, rv, out, inc);
            f(pos + i + 1, canonical(fw, rv));
        }
    }
}

impl<'a> Iterator for BlindNtHashIter<'a> {
    type Item = (usize, Vec<u64>);

    fn next(&mut self) -> Option<Self::Item> {
        if self.first {
            self.first = false;
            return Some((self.hasher.pos() as usize, self.hasher.hashes().to_vec()));
        }

        let cur = self.hasher.pos() as usize;
        if cur >= self.end {
            return None;
        }

        let incoming = self.seq[cur + self.hasher.k as usize];
        self.hasher.roll(incoming);

        Some((self.hasher.pos() as usize, self.hasher.hashes().to_vec()))
    }
}

/// Allocation-free iterator yielding `(pos, canonical_hash)` for each window.
/// Created by [`BlindNtHashIter::canonical`].
pub struct BlindNtHashCanonicalIter<'a> {
    inner: BlindNtHashIter<'a>,
}

impl Iterator for BlindNtHashCanonicalIter<'_> {
    type Item = (usize, u64);

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        let it = &mut self.inner;
        let h = &mut it.hasher;
        if it.first {
            it.first = false;
        } else {
            let cur = h.pos as usize;
            if cur >= it.end {
                return None;
            }
            // Read both bases straight from the sequence; the ring-buffer
            // window is not needed (nor kept up to date) on this path.
            let char_out = it.seq[cur];
            let char_in = it.seq[cur + h.k as usize];
            h.fwd_hash = next_forward_hash(&h.srol_k, h.fwd_hash, char_out, char_in);
            h.rev_hash = next_reverse_hash(&h.srol_k, h.rev_hash, char_out, char_in);
            h.pos += 1;
        }
        Some((h.pos as usize, canonical(h.fwd_hash, h.rev_hash)))
    }

    #[inline]
    fn fold<B, F: FnMut(B, Self::Item) -> B>(self, init: B, mut f: F) -> B {
        let mut acc = Some(init);
        self.inner.for_each_canonical(|pos, hash| {
            acc = Some(f(acc.take().unwrap(), (pos, hash)));
        });
        acc.unwrap()
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        let it = &self.inner;
        let n = it.end.saturating_sub(it.hasher.pos as usize) + usize::from(it.first);
        (n, Some(n))
    }
}

impl ExactSizeIterator for BlindNtHashCanonicalIter<'_> {}
impl std::iter::FusedIterator for BlindNtHashCanonicalIter<'_> {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn too_short_sequence_errors_without_panicking() {
        assert_eq!(
            BlindNtHash::new(b"ACG", 4, 1, 0).err(),
            Some(NtHashError::SequenceTooShort { seq_len: 3, k: 4 })
        );
    }
}
