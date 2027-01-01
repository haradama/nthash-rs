//! Hash consecutive windows in parallel. Each lane tracks one start position.
//! The packed codes preserve both strand indices, including masked byte aliases.
use super::{SeedNtHash, SeedTab, CODES};
use crate::util::extend_canonical;

const BLOCK: usize = 64;
const MAX_K: usize = 512;
const MAX_SEEDS: usize = 32;
// Bits 0..=2 encode the forward seed, bits 3..=5 the reverse seed.
// Invalid is code 4, so OR-ing bit 2 across care sites flags a bad window.
// Each kernel returns one such bit per start, combined across all masks.
const PACKED: [u8; 256] = {
    let mut codes = [0; 256];
    let mut i = 0;
    while i < 256 {
        let (f, r) = CODES[i];
        codes[i] = f as u8 | ((r as u8) << 3);
        i += 1;
    }
    codes
};

// AVX2 VPERMD addresses 32-bit halves. Precompute both indices for
// each 64-bit contribution once per input byte, shared across all sites.
// Bits 0..2 and 4..6 select the forward and reverse entries respectively.
// The forward invalid flag is bit 3 in each byte.
#[cfg(target_arch = "x86_64")]
const PAIRS: [u16; 256] = {
    let mut pairs = [0; 256];
    let mut i = 0;
    while i < 256 {
        let (f, r) = CODES[i];
        let lo = ((f as u16) << 1) | ((r as u16) << 5);
        pairs[i] = lo | ((lo | 0x11) << 8);
        i += 1;
    }
    pairs
};

type Row = [u64; BLOCK];
type Output = [Row; MAX_SEEDS];

impl SeedNtHash<'_> {
    // Return true if the entire suffix was consumed. Otherwise roll() can
    // initialize the tail at the first unprocessed window.
    pub(super) fn bulk(&mut self, emit: &mut impl FnMut(usize, &[u64])) -> bool {
        let tabs = self.seeds.tabs();
        let start = self.pos + usize::from(self.initialized);
        let remaining = self.seq.len() - self.k + 1 - start;
        if remaining < BLOCK || self.k > MAX_K || tabs.is_empty() || tabs.len() > MAX_SEEDS {
            return false;
        }
        // A full mask is contiguous. The canonical bulk iterator uses the
        // existing rolling kernels. Request no hash buffer so it allocates
        // nothing. Control bytes can alias complement seeds, so leave them
        // to the spaced-seed implementation.
        if tabs.len() == 1
            && tabs[0].care.len() == self.k
            && remaining >= 1024
            && self.seq[start..].iter().all(|&b| b >= 8)
        {
            let k = self.k;
            let scan = crate::NtHashBuilder::new(self.seq)
                .k(k as u16)
                .pos(start)
                .num_hashes(0)
                .finish()
                .expect("valid spaced-seed bounds");
            if self.num_hashes == 1 {
                scan.for_each_canonical(|pos, hash| emit(pos, std::slice::from_ref(&hash)));
            } else {
                scan.for_each_canonical(|pos, hash| {
                    extend_canonical(hash, k as u32, &mut self.hashes);
                    emit(pos, &self.hashes);
                });
            }
            return true;
        }
        // SIMD recomputes from care sites. Prefer rolling when there are
        // substantially fewer run boundaries than care sites.
        let work: usize = tabs.iter().map(|t| t.care.len()).sum();
        let scalar: usize = tabs
            .iter()
            .map(|t| {
                if t.rollable {
                    t.left.len() * 2
                } else {
                    t.care.len()
                }
            })
            .sum();
        #[cfg(target_arch = "x86_64")]
        {
            if remaining >= 2 * BLOCK && work <= 4 * scalar && is_x86_feature_detected!("avx512f") {
                // SAFETY: AVX-512F was detected above.
                return self.blocks(start, emit, &PACKED, |t, c, o| unsafe { eight(t, c, o) });
            }
            if work <= 2 * scalar && is_x86_feature_detected!("avx2") {
                // SAFETY: AVX2 was detected above.
                return self.blocks(start, emit, &PAIRS, |t, c, o| unsafe { four(t, c, o) });
            }
        }
        #[cfg(target_arch = "aarch64")]
        if work == scalar && std::arch::is_aarch64_feature_detected!("neon") {
            // SAFETY: NEON was detected above.
            return self.blocks(start, emit, &PACKED, |t, c, o| unsafe { two(t, c, o) });
        }
        false
    }

    fn blocks<T: Copy>(
        &mut self,
        mut start: usize,
        emit: &mut impl FnMut(usize, &[u64]),
        lookup: &[T; 256],
        kernel: impl Fn(&[SeedTab], &[T], &mut Output) -> u64,
    ) -> bool {
        let tabs = self.seeds.tabs();
        let mut codes = [lookup[0]; BLOCK + MAX_K];
        let mut output = [[0; BLOCK]; MAX_SEEDS];
        let end = self.seq.len() - self.k + 1;
        while end - start >= BLOCK {
            let input = &self.seq[start..start + BLOCK + self.k - 1];
            for (slot, &byte) in codes.iter_mut().zip(input) {
                *slot = lookup[byte as usize];
            }
            let mut valid = !kernel(tabs, &codes, &mut output);
            while valid != 0 {
                let lane = valid.trailing_zeros() as usize;
                valid &= valid - 1;
                if self.num_hashes == 1 {
                    for (out, row) in self.hashes.iter_mut().zip(&output) {
                        *out = row[lane];
                    }
                } else {
                    for (out, row) in self.hashes.chunks_exact_mut(self.num_hashes).zip(&output) {
                        extend_canonical(row[lane], self.k as u32, out);
                    }
                }
                emit(start + lane, &self.hashes);
            }
            start += BLOCK;
        }
        if start == end {
            return true;
        }
        self.pos = start;
        self.initialized = false;
        false
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f")]
unsafe fn eight(tabs: &[SeedTab], codes: &[u8], output: &mut Output) -> u64 {
    use std::arch::x86_64::*;
    let mut bad = _mm512_setzero_si512();
    for (tab, row) in tabs.iter().zip(output) {
        // Reuse each pair of rotations for the entire 64-window block.
        // Independent accumulators let the CPU overlap the permutations.
        let mut fw = [_mm512_setzero_si512(); 8];
        let mut rv = fw;
        for site in &tab.care {
            let input = &codes[site.off..site.off + BLOCK];
            // Track invalid sites in the packed bytes before widening.
            // SAFETY: input contains exactly BLOCK (64) bytes.
            bad = _mm512_or_si512(bad, unsafe { _mm512_loadu_si512(input.as_ptr().cast()) });
            // SAFETY: both tables contain five u64s. Invalid lanes are
            // discarded by the mask, so only four entries are needed.
            let f = unsafe { _mm512_zextsi256_si512(_mm256_loadu_si256(site.fwd.as_ptr().cast())) };
            let r = unsafe { _mm512_zextsi256_si512(_mm256_loadu_si256(site.rev.as_ptr().cast())) };
            for (i, bytes) in input.as_chunks::<8>().0.iter().enumerate() {
                let idx = _mm512_cvtepu8_epi64(_mm_cvtsi64_si128(i64::from_le_bytes(*bytes)));
                fw[i] = _mm512_xor_si512(fw[i], _mm512_permutexvar_epi64(idx, f));
                rv[i] = _mm512_xor_si512(
                    rv[i],
                    _mm512_permutexvar_epi64(_mm512_srli_epi64::<3>(idx), r),
                );
            }
        }
        for (i, chunk) in row.as_chunks_mut::<8>().0.iter_mut().enumerate() {
            // SAFETY: the chunk contains exactly eight u64s.
            unsafe {
                _mm512_storeu_si512(chunk.as_mut_ptr().cast(), _mm512_add_epi64(fw[i], rv[i]))
            };
        }
    }
    // Move the invalid flag in each byte to its sign bit and extract
    // both halves without requiring AVX-512BW.
    let flags = _mm512_slli_epi64::<5>(bad);
    let lo = _mm256_movemask_epi8(_mm512_castsi512_si256(flags)) as u32;
    let hi = _mm256_movemask_epi8(_mm512_extracti64x4_epi64::<1>(flags)) as u32;
    lo as u64 | ((hi as u64) << 32)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn four(tabs: &[SeedTab], codes: &[u16], output: &mut Output) -> u64 {
    use std::arch::x86_64::*;
    let mut invalid = 0;
    for (tab, row) in tabs.iter().zip(output) {
        // Four independent vectors reuse the same table loads.
        for (base, group) in row.as_chunks_mut::<16>().0.iter_mut().enumerate() {
            let mut fw = [_mm256_setzero_si256(); 4];
            let mut rv = fw;
            let mut bad = _mm256_setzero_si256();
            for site in &tab.care {
                let off = site.off + base * 16;
                let input = &codes[off..off + 16];
                // SAFETY: input has sixteen u16s, each table has five u64s.
                let packed = unsafe { _mm256_loadu_si256(input.as_ptr().cast()) };
                bad = _mm256_or_si256(bad, packed);
                let f = unsafe { _mm256_loadu_si256(site.fwd.as_ptr().cast()) };
                let r = unsafe { _mm256_loadu_si256(site.rev.as_ptr().cast()) };
                for (i, bytes) in input.as_chunks::<4>().0.iter().enumerate() {
                    // SAFETY: four consecutive u16s supply the eight indices.
                    let indices =
                        _mm256_cvtepu8_epi32(unsafe { _mm_loadl_epi64(bytes.as_ptr().cast()) });
                    fw[i] = _mm256_xor_si256(fw[i], _mm256_permutevar8x32_epi32(f, indices));
                    rv[i] = _mm256_xor_si256(
                        rv[i],
                        _mm256_permutevar8x32_epi32(r, _mm256_srli_epi32::<4>(indices)),
                    );
                }
            }
            // Move the invalid bit to the sign position. Signed packing
            // preserves each sign, yielding a single bit per window.
            let flags = _mm256_slli_epi16::<12>(bad);
            let bytes = _mm_packs_epi16(
                _mm256_castsi256_si128(flags),
                _mm256_extracti128_si256::<1>(flags),
            );
            invalid |= (_mm_movemask_epi8(bytes) as u64) << (16 * base);
            for (i, chunk) in group.as_chunks_mut::<4>().0.iter_mut().enumerate() {
                // SAFETY: each chunk holds exactly four u64s.
                unsafe {
                    _mm256_storeu_si256(chunk.as_mut_ptr().cast(), _mm256_add_epi64(fw[i], rv[i]))
                };
            }
        }
    }
    invalid
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn two(tabs: &[SeedTab], codes: &[u8], output: &mut Output) -> u64 {
    use std::arch::aarch64::*;
    let mut invalid = 0;
    let offsets = vreinterpretq_u8_u64(vdupq_n_u64(0x0706050403020100));
    let repeat = vcombine_u8(vdup_n_u8(0), vdup_n_u8(1));
    for (tab, row) in tabs.iter().zip(output) {
        for (i, chunk) in row.chunks_exact_mut(2).enumerate() {
            let mut fw = vdupq_n_u8(0);
            let mut rv = fw;
            let mut bad = 0u16;
            for site in &tab.care {
                let off = site.off + 2 * i;
                let pair = u16::from_le_bytes([codes[off], codes[off + 1]]);
                bad |= pair;
                // Each code selects the eight bytes of one table entry.
                let bytes = vqtbl1q_u8(vreinterpretq_u8_u16(vdupq_n_u16(pair)), repeat);
                let lookup = |table: &[u64; 5], v| {
                    let idx = vorrq_u8(vandq_u8(v, vdupq_n_u8(24)), offsets);
                    // SAFETY: the table contains at least 32 readable bytes.
                    let values = unsafe { vld1q_u8_x2(table.as_ptr().cast()) };
                    vqtbl2q_u8(values, idx)
                };
                fw = veorq_u8(fw, lookup(&site.fwd, vshlq_n_u8::<3>(bytes)));
                rv = veorq_u8(rv, lookup(&site.rev, bytes));
            }
            let mask = ((bad >> 2) & 1) | ((bad >> 9) & 2);
            invalid |= (mask as u64) << (2 * i);
            let sum = vaddq_u64(vreinterpretq_u64_u8(fw), vreinterpretq_u64_u8(rv));
            // SAFETY: the chunk contains exactly two u64s.
            unsafe { vst1q_u64(chunk.as_mut_ptr(), sum) };
        }
    }
    invalid
}
