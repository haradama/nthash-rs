//! **Batch canonical hashing of many reads.**
//!
//! [`ReadHasher`] is built once for a given `k` and then hashes any number of
//! reads, emitting the canonical hash of every k-mer through a callback. All
//! per-`k` setup (the rolling constants) is paid once, and nothing is
//! allocated per read or per k-mer — the natural shape of read processing in
//! sequencing, where inputs are millions of short reads. Reads may differ in
//! length, but each must be at least `k` long.
//!
//! Equal-length reads with 32 to 512 rolling steps can run in parallel:
//! eight with AVX-512F, four with AVX2, or two with AArch64 NEON.
//! Long reads can also fill the lanes with consecutive ranges of k-mer
//! starts. A bounded stack buffer preserves callback order, and short
//! remainders use the scalar roll.
//!
//! Like [`BlindNtHash`](crate::blind), this fast path assumes **N-free A/C/G/T**
//! input: it does not skip ambiguous bases. Use [`NtHash`](crate::kmer) when the
//! input may contain `N`.
//!
//! ```
//! use nthash_rs::batch::ReadHasher;
//! # fn main() -> nthash_rs::Result<()> {
//! let reads: &[&[u8]] = &[b"ACGTACGT", b"TTGGCCAA", b"GATTACAG", b"CCGGTTAA"];
//! let hasher = ReadHasher::new(4)?;
//! let mut count = 0;
//! hasher.hash_reads(reads, |_read_idx, _pos, _hash| count += 1)?;
//! assert_eq!(count, reads.len() * (8 - 4 + 1));
//! # Ok(()) }
//! ```

use crate::{
    kmer::{base_forward_hash, base_reverse_hash},
    tables::RollConsts,
    util::canonical,
    NtHashError, Result,
};

#[cfg(all(target_arch = "aarch64", target_endian = "little"))]
mod aarch64;
#[cfg(target_arch = "x86_64")]
mod x86_64;

/// Batch hasher for many N-free reads.
///
/// Construct once for a given `k`, then call [`hash_reads`](Self::hash_reads)
/// with each batch. Emits the canonical (strand-independent) hash of every
/// k-mer via a callback, allocating nothing per k-mer.
pub struct ReadHasher {
    k: u16,
    consts: RollConsts,
}

// Bound the temporary output buffer to 32 KiB plus the initial row.
const MAX_STEPS: usize = 512;

impl ReadHasher {
    /// Create a batch hasher for k-mer length `k` (`> 0`).
    pub fn new(k: u16) -> Result<Self> {
        if k == 0 {
            return Err(NtHashError::InvalidK);
        }
        Ok(Self {
            k,
            consts: RollConsts::new(k),
        })
    }

    pub(crate) fn supports_long_run(k: u16) -> bool {
        #[cfg(target_arch = "x86_64")]
        let supported = {
            let avx2 = is_x86_feature_detected!("avx2");
            avx2 || is_x86_feature_detected!("avx512f")
        };
        #[cfg(all(target_arch = "aarch64", target_endian = "little"))]
        let supported = std::arch::is_aarch64_feature_detected!("neon");
        #[cfg(not(any(
            target_arch = "x86_64",
            all(target_arch = "aarch64", target_endian = "little")
        )))]
        let supported = false;
        supported && k as usize <= MAX_STEPS + 1
    }

    /// Reuse the rolling tables already built by the contiguous hasher.
    pub(crate) fn for_long_run(k: u16, consts: &RollConsts) -> Option<Self> {
        Self::supports_long_run(k).then(|| Self {
            k,
            consts: consts.clone(),
        })
    }

    /// Hash every k-mer of every read, invoking `f(read_idx, pos, hash)` where
    /// `hash` is the canonical hash of the k-mer at `pos` within `reads[read_idx]`.
    ///
    /// Reads are processed one after another, each from its first k-mer to its
    /// last, so calls arrive ordered by `read_idx`, then `pos`.
    ///
    /// Reads may differ in length, but each must be at least `k` long. Input is
    /// assumed N-free A/C/G/T (ambiguous bases are not skipped).
    ///
    /// # Errors
    /// [`NtHashError::SequenceTooShort`] if any read is shorter than `k` — the
    /// same error [`NtHash::new`](crate::NtHash::new) reports for such a
    /// sequence. Lengths are checked up front, so `f` is never called for a
    /// rejected batch.
    pub fn hash_reads<R, F>(&self, reads: &[R], mut f: F) -> Result<()>
    where
        R: AsRef<[u8]>,
        F: FnMut(usize, usize, u64),
    {
        let k = self.k as usize;
        if let Some(r) = reads.iter().find(|r| r.as_ref().len() < k) {
            return Err(NtHashError::SequenceTooShort {
                seq_len: r.as_ref().len(),
                k: self.k,
            });
        }
        // Even one long read can fill a vector with adjacent ranges of starts.
        #[cfg(any(
            target_arch = "x86_64",
            all(target_arch = "aarch64", target_endian = "little")
        ))]
        let long = || k <= MAX_STEPS + 1 && reads.iter().any(|r| r.as_ref().len() - k > MAX_STEPS);
        #[cfg(target_arch = "x86_64")]
        {
            if (reads.len() >= 8 || long()) && is_x86_feature_detected!("avx512f") {
                let kernel = Self::eight_kernel(is_x86_feature_detected!("avx512vbmi"));
                self.groups(reads, f, |batch, hashes| {
                    // SAFETY: both kernels require AVX-512F. The VBMI
                    // variant is selected only when that feature is present.
                    unsafe { kernel(self, batch, hashes) }
                });
                return Ok(());
            }
            if (reads.len() >= 4 || long()) && is_x86_feature_detected!("avx2") {
                self.groups(reads, f, |batch, hashes| {
                    // SAFETY: AVX2 is detected above.
                    unsafe { self.hash_four(batch, hashes) }
                });
                return Ok(());
            }
        }
        #[cfg(all(target_arch = "aarch64", target_endian = "little"))]
        if (reads.len() >= 2 || long()) && std::arch::is_aarch64_feature_detected!("neon") {
            self.groups(reads, f, |batch, hashes| {
                // SAFETY: NEON is detected above.
                unsafe { self.hash_two(batch, hashes) }
            });
            return Ok(());
        }
        for (read_idx, read) in reads.iter().enumerate() {
            self.hash_one(read_idx, read.as_ref(), &mut f);
        }
        Ok(())
    }

    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "aarch64", target_endian = "little")
    ))]
    fn groups<const N: usize, R: AsRef<[u8]>>(
        &self,
        reads: &[R],
        mut emit: impl FnMut(usize, usize, u64),
        kernel: impl Fn([&[u8]; N], &mut [[u64; N]; MAX_STEPS + 1]),
    ) {
        let mut hashes = [[0u64; N]; MAX_STEPS + 1];
        for (group_idx, group) in reads.chunks(N).enumerate() {
            let start = group_idx * N;
            if let Some(full) = group.first_chunk::<N>() {
                let batch = full.each_ref().map(AsRef::as_ref);
                let len = batch[0].len();
                let steps = len - self.k as usize;
                if (32..=MAX_STEPS).contains(&steps) && batch.map(<[u8]>::len) == [len; N] {
                    kernel(batch, &mut hashes);
                    // Rows are positions, columns are reads. Emit in column order.
                    for i in 0..N {
                        for (pos, row) in hashes[..=steps].iter().enumerate() {
                            emit(start + i, pos, row[i]);
                        }
                    }
                    continue;
                }
            }
            for (i, read) in group.iter().enumerate() {
                let read = read.as_ref();
                let k = self.k as usize;
                let windows = read.len() - k + 1;
                let mut base = 0;
                // Partition output starts, not input bytes. Adjacent slices
                // overlap by k-1 bases, so every window is emitted exactly once.
                // Require enough work per lane to amortize reinitialization.
                while k <= MAX_STEPS + 1 && windows - base >= N * k.max(64) {
                    let width = ((windows - base) / N).min(MAX_STEPS + 1);
                    let batch = std::array::from_fn(|lane| {
                        let offset = base + lane * width;
                        &read[offset..offset + width + k - 1]
                    });
                    kernel(batch, &mut hashes);
                    for lane in 0..N {
                        for (pos, row) in hashes[..width].iter().enumerate() {
                            emit(start + i, base + lane * width + pos, row[lane]);
                        }
                    }
                    base += N * width;
                }
                if base < windows {
                    self.hash_one(start + i, &read[base..], &mut |ri, p, h| {
                        emit(ri, base + p, h)
                    });
                }
            }
        }
    }

    /// Roll one read (of length `>= k`), emitting every k-mer's canonical hash.
    #[inline]
    fn hash_one<F: FnMut(usize, usize, u64)>(&self, ri: usize, read: &[u8], f: &mut F) {
        let k = self.k as usize;
        let c = &self.consts;
        let mut fwd = base_forward_hash(read, self.k);
        let mut rev = base_reverse_hash(read, self.k);
        f(ri, 0, canonical(fwd, rev));
        // Zipping the outgoing and incoming bases avoids per-base bounds checks.
        for (pos, (&out, &inc)) in read.iter().zip(&read[k..]).enumerate() {
            (fwd, rev) = c.roll(fwd, rev, out, inc);
            f(ri, pos + 1, canonical(fwd, rev));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::BlindNtHashBuilder;
    use std::collections::BTreeMap;

    /// Reference: per-read canonical hashes via `BlindNtHash`.
    fn reference(reads: &[&[u8]], k: u16) -> BTreeMap<(usize, usize), u64> {
        let mut m = BTreeMap::new();
        for (ri, r) in reads.iter().enumerate() {
            BlindNtHashBuilder::new(r)
                .k(k)
                .num_hashes(1)
                .finish()
                .unwrap()
                .for_each_hash(|pos, h| {
                    m.insert((ri, pos), h[0]);
                });
        }
        m
    }

    fn batch(reads: &[&[u8]], k: u16) -> BTreeMap<(usize, usize), u64> {
        let mut m = BTreeMap::new();
        ReadHasher::new(k)
            .unwrap()
            .hash_reads(reads, |ri, pos, h| {
                m.insert((ri, pos), h);
            })
            .unwrap();
        m
    }

    #[test]
    fn parallel_groups_match_scalar_in_order() {
        let mut x = 123u32;
        for k in [1, 31, 65] {
            let hasher = ReadHasher::new(k).unwrap();
            for steps in (31..=39).chain([119, 512, 513, 519]) {
                let reads: Vec<Vec<u8>> = (0..27)
                    .map(|i| {
                        (0..k as usize + steps + usize::from(i == 9))
                            .map(|_| {
                                x = x.wrapping_mul(1664525).wrapping_add(1013904223);
                                b"ACGTacgt"[(x >> 29) as usize]
                            })
                            .collect()
                    })
                    .collect();
                // Seven reads exercise AVX2 even on AVX-512 machines.
                for reads in [&reads[..7], &reads[..]] {
                    let mut expected = Vec::new();
                    for (i, read) in reads.iter().enumerate() {
                        hasher.hash_one(i, read, &mut |r, p, h| expected.push((r, p, h)));
                    }
                    let mut expected = expected.into_iter();
                    hasher
                        .hash_reads(reads, |r, p, h| {
                            assert_eq!(expected.next(), Some((r, p, h)));
                        })
                        .unwrap();
                    assert_eq!(expected.next(), None);
                }
            }
        }
    }

    #[test]
    fn long_read_tiles_match_scalar_at_boundaries() {
        let mut x = 123u32;
        let read: Vec<_> = (0..12000)
            .map(|_| {
                x = x.wrapping_mul(1664525).wrapping_add(1013904223);
                b"ACGTacgt"[(x >> 29) as usize]
            })
            .collect();
        for k in [1, 31, 97, 514] {
            let hasher = ReadHasher::new(k).unwrap();
            for windows in [513, 514, 1026, 2052, 4103, 4104, 4105, 10007] {
                let seq = &read[..windows + k as usize - 1];
                let mut expected = Vec::new();
                hasher.hash_one(0, seq, &mut |_, p, h| expected.push((p, h)));
                let mut expected = expected.into_iter();
                hasher
                    .hash_reads(&[seq], |ri, p, h| {
                        assert_eq!(ri, 0);
                        assert_eq!(expected.next(), Some((p, h)));
                    })
                    .unwrap();
                assert_eq!(expected.next(), None);
            }
        }
    }

    #[test]
    fn matches_blind_for_every_read() {
        let reads: &[&[u8]] = &[
            b"ACGTACGTACGT",
            b"TTGGCCAATTGG",
            b"GATTACAGATTA",
            b"CCGGTTAACCGG",
            b"AAAACCCCGGGG",
            b"TACGTACGTACG",
        ];
        for k in [1u16, 2, 4, 7, 12] {
            assert_eq!(batch(reads, k), reference(reads, k), "k={k}");
        }
    }

    /// Reads of different lengths are each hashed in full, exactly as if they
    /// had been hashed alone.
    #[test]
    fn mixed_lengths_match_blind() {
        let reads: &[&[u8]] = &[b"ACGT", b"ACGTACGTACGTTGCA", b"TTGGC", b"GATTACAGATTACA"];
        for k in [1u16, 3, 4] {
            let got = batch(reads, k);
            assert_eq!(got, reference(reads, k), "k={k}");
            for (ri, r) in reads.iter().enumerate() {
                let n = got.keys().filter(|&&(i, _)| i == ri).count();
                assert_eq!(n, r.len() - k as usize + 1, "read {ri}, k={k}");
            }
        }
    }

    /// Hash `reads` and report the outcome together with how many k-mers were
    /// emitted.
    fn outcome(k: u16, reads: &[&[u8]]) -> (Result<()>, usize) {
        let mut calls = 0;
        let res = ReadHasher::new(k)
            .unwrap()
            .hash_reads(reads, |_, _, _| calls += 1);
        (res, calls)
    }

    /// A read shorter than `k` is rejected with the same error `NtHash::new`
    /// gives, before anything is emitted — even for reads ahead of it.
    #[test]
    fn read_shorter_than_k_errors_before_emitting() {
        let too_short = NtHashError::SequenceTooShort { seq_len: 3, k: 5 };
        let reads: &[&[u8]] = &[b"ACGTAC", b"TTGGCC", b"ACG", b""];
        assert_eq!(outcome(5, reads), (Err(too_short.clone()), 0));
        assert_eq!(
            crate::NtHash::new(b"ACG", 5, 1, 0).err(),
            Some(too_short),
            "batch and single-sequence hashers must agree"
        );
        // Without the short reads the batch is accepted and fully emitted.
        assert_eq!(outcome(5, &reads[..2]), (Ok(()), 4));
    }

    #[test]
    fn short_read_after_full_group_rejects_entire_batch() {
        let read = [b'A'; 150];
        let mut reads = [read.as_slice(); 17];
        reads[9] = &read[..100];
        assert_eq!(outcome(31, &reads[..5]), (Ok(()), 5 * 120));
        assert_eq!(outcome(31, &reads), (Ok(()), 16 * 120 + 70));
        reads[16] = b"A";
        assert_eq!(outcome(31, &reads).1, 0);
    }

    #[test]
    fn empty_batch_ok() {
        assert_eq!(outcome(4, &[]), (Ok(()), 0));
    }

    #[test]
    fn zero_k_is_rejected() {
        assert_eq!(ReadHasher::new(0).err(), Some(NtHashError::InvalidK));
    }

    /// Calls arrive ordered by read, then by position within the read.
    #[test]
    fn emits_in_read_then_position_order() {
        let reads = ["ACGTACGT", "TTGGCCAA", "GATTACAG", "CCGGTTAA", "AAAACCCC"];
        let mut seen = Vec::new();
        ReadHasher::new(5)
            .unwrap()
            .hash_reads(&reads, |ri, pos, _| seen.push((ri, pos)))
            .unwrap();
        let expected: Vec<(usize, usize)> = (0..reads.len())
            .flat_map(|ri| (0..4).map(move |pos| (ri, pos)))
            .collect();
        assert_eq!(seen, expected);
    }
}
