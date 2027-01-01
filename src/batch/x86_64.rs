use super::{base_forward_hash, base_reverse_hash, ReadHasher, MAX_STEPS};

use std::arch::x86_64::__m512i;

type Eight = unsafe fn(&ReadHasher, [&[u8]; 8], &mut [[u64; 8]; MAX_STEPS + 1]);

impl ReadHasher {
    pub(super) fn eight_kernel(vbmi: bool) -> Eight {
        if vbmi {
            Self::hash_eight_vbmi
        } else {
            Self::hash_eight
        }
    }

    #[target_feature(enable = "avx2")]
    pub(super) unsafe fn hash_four(
        &self,
        reads: [&[u8]; 4],
        hashes: &mut [[u64; 4]; MAX_STEPS + 1],
    ) {
        use crate::tables::sror;
        use std::arch::x86_64::*;
        use std::mem::transmute;
        let k = self.k as usize;
        let steps = reads[0].len() - k;
        // SAFETY: both types represent four 64-bit lanes with no invalid bits.
        let vector = |a| unsafe { transmute::<[u64; 4], __m256i>(a) };
        let lanes = |v| unsafe { transmute::<__m256i, [u64; 4]>(v) };
        let mut fw = vector(reads.map(|r| base_forward_hash(r, self.k)));
        let mut rv = vector(reads.map(|r| base_reverse_hash(r, self.k)));
        hashes[0] = lanes(_mm256_add_epi64(fw, rv));
        let c = &self.consts;
        let out_f = vector(c.srolk);
        let in_f = vector(c.seed);
        let out_r = vector(c.seed_rc.map(sror));
        let in_r = vector(c.srolk_rc.map(sror));
        for pos in (0..steps).step_by(8) {
            let count = (steps - pos).min(8);
            let offset = pos + count - 8;
            let load = |i: usize| {
                let bytes =
                    vector(reads.map(|r| u64::from_le_bytes(r[i..i + 8].try_into().unwrap())));
                _mm256_srlv_epi64(bytes, _mm256_set1_epi64x(((8 - count) * 8) as i64))
            };
            let out = load(offset);
            let inc = load(offset + k);
            // Prepare four pairs of VPERMD indices per 64-bit lane.
            // ASCII bits 1 and 2 give 2*code, with bit 0 set in the
            // second copy to select the upper 32 bits of each entry.
            let pairs = |v| {
                _mm256_or_si256(
                    _mm256_and_si256(v, _mm256_set1_epi8(6)),
                    _mm256_set1_epi64x(0x0101010100000000),
                )
            };
            for (group, rows) in hashes[pos + 1..=pos + count].chunks_mut(4).enumerate() {
                let duplicate = |v| {
                    if group == 0 {
                        _mm256_shuffle_epi32::<0xa0>(v)
                    } else {
                        _mm256_shuffle_epi32::<0xf5>(v)
                    }
                };
                let mut a = pairs(duplicate(out));
                let mut b = pairs(duplicate(inc));
                for row in rows {
                    let correction = |x, y| {
                        _mm256_xor_si256(
                            _mm256_permutevar8x32_epi32(x, a),
                            _mm256_permutevar8x32_epi32(y, b),
                        )
                    };
                    let cf = correction(out_f, in_f);
                    let cr = correction(out_r, in_r);
                    a = _mm256_srli_epi32::<8>(a);
                    b = _mm256_srli_epi32::<8>(b);
                    let mask = |v, m| _mm256_and_si256(v, _mm256_set1_epi64x(m));
                    let xor = _mm256_xor_si256;
                    // Each half of the forward wrap contributes one bit.
                    // Select the appropriate shift per dword before masking.
                    let wrap = _mm256_blend_epi32::<0xaa>(
                        _mm256_srli_epi64::<32>(fw),
                        _mm256_srli_epi64::<30>(fw),
                    );
                    let left = xor(
                        mask(_mm256_slli_epi64::<1>(fw), !(1 << 33)),
                        mask(wrap, (1 << 33) | 1),
                    );
                    let right = xor(
                        mask(_mm256_srli_epi64::<1>(rv), !(1 << 32)),
                        xor(
                            mask(_mm256_slli_epi64::<32>(rv), 1 << 32),
                            mask(_mm256_slli_epi64::<30>(rv), i64::MIN),
                        ),
                    );
                    fw = xor(left, cf);
                    rv = xor(right, cr);
                    *row = lanes(_mm256_add_epi64(fw, rv));
                }
            }
        }
    }

    #[target_feature(enable = "avx512f,avx512vbmi")]
    unsafe fn hash_eight_vbmi(&self, reads: [&[u8]; 8], hashes: &mut [[u64; 8]; MAX_STEPS + 1]) {
        use std::arch::x86_64::*;
        // Each control byte selects the source bit for the bottom of
        // that output byte. Only the two wrap bits survive the blend:
        // forward 32 -> 0 and 63 -> 33 (62 + 1), reverse 0 -> 32
        // and 33 -> 63 (26 + 7).
        self.hash_eight_with(reads, hashes, |fw, rv| {
            (
                _mm512_multishift_epi64_epi8(_mm512_set1_epi64(32 | (62 << 32)), fw),
                _mm512_multishift_epi64_epi8(_mm512_set1_epi64(26 << 56), rv),
            )
        });
    }

    #[target_feature(enable = "avx512f")]
    unsafe fn hash_eight(&self, reads: [&[u8]; 8], hashes: &mut [[u64; 8]; MAX_STEPS + 1]) {
        use std::arch::x86_64::*;
        self.hash_eight_with(reads, hashes, |fw, rv| {
            (
                _mm512_ternarylogic_epi64::<0xca>(
                    _mm512_set1_epi64(1),
                    _mm512_srli_epi64::<32>(fw),
                    _mm512_srli_epi64::<30>(fw),
                ),
                _mm512_ternarylogic_epi64::<0xca>(
                    _mm512_set1_epi64(i64::MIN),
                    _mm512_slli_epi64::<30>(rv),
                    _mm512_slli_epi64::<32>(rv),
                ),
            )
        });
    }

    #[target_feature(enable = "avx512f")]
    #[inline]
    fn hash_eight_with(
        &self,
        reads: [&[u8]; 8],
        hashes: &mut [[u64; 8]; MAX_STEPS + 1],
        wrap: impl Fn(__m512i, __m512i) -> (__m512i, __m512i),
    ) {
        use std::arch::x86_64::*;
        use std::mem::transmute;
        let k = self.k as usize;
        let steps = reads[0].len() - k;
        // SAFETY: a vector has exactly eight u64 lanes, all bit patterns valid.
        let vector = |a: [u64; 8]| unsafe { transmute::<[u64; 8], __m512i>(a) };
        let mut fw = vector(reads.map(|r| base_forward_hash(r, self.k)));
        let mut rv = vector(reads.map(|r| base_reverse_hash(r, self.k)));
        let [fa, fb]: [[u64; 8]; 2] = self.consts.next_fwd.as_chunks::<8>().0.try_into().unwrap();
        let [ra, rb]: [[u64; 8]; 2] = self.consts.next_rev.as_chunks::<8>().0.try_into().unwrap();
        // SAFETY: same lane layout as above.
        let lanes = |v| unsafe { transmute::<__m512i, [u64; 8]>(v) };
        hashes[0] = lanes(_mm512_add_epi64(fw, rv));
        for pos in (0..steps).step_by(8) {
            let count = (steps - pos).min(8);
            // Overlap the last load with the previous one for a short tail,
            // then shift out the already processed bytes.
            let offset = pos + count - 8;
            let load = |i: usize| {
                vector(reads.map(|r| u64::from_le_bytes(r[i..i + 8].try_into().unwrap())))
            };
            let out = load(offset);
            let inc = load(offset + k);
            // Pack eight RollConsts::roll_index values per lane. The
            // permutation uses only the low four bits of each lane.
            let packed = _mm512_slli_epi64::<1>(out);
            let mut indices = _mm512_or_si512(
                _mm512_and_si512(packed, _mm512_set1_epi8(12)),
                _mm512_and_si512(_mm512_srli_epi64::<1>(inc), _mm512_set1_epi8(3)),
            );
            indices = _mm512_srlv_epi64(indices, _mm512_set1_epi64(((8 - count) * 8) as i64));
            for row in &mut hashes[pos + 1..=pos + count] {
                let cf = _mm512_permutex2var_epi64(vector(fa), indices, vector(fb));
                let cr = _mm512_permutex2var_epi64(vector(ra), indices, vector(rb));
                indices = _mm512_srli_epi64::<8>(indices);
                // Ternary truth table 0xca selects bits from the second
                // operand where the first is set, otherwise from the third.
                let blend =
                    |mask, a, b| _mm512_ternarylogic_epi64::<0xca>(_mm512_set1_epi64(mask), a, b);
                let (lf, rr) = wrap(fw, rv);
                let left = blend(1 | (1 << 33), lf, _mm512_slli_epi64::<1>(fw));
                let right = blend(i64::MIN | (1 << 32), rr, _mm512_srli_epi64::<1>(rv));
                fw = _mm512_xor_si512(cf, left);
                rv = _mm512_xor_si512(cr, right);
                *row = lanes(_mm512_add_epi64(fw, rv));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn avx512_variants_match_scalar_for_all_tail_lengths() {
        let avx = is_x86_feature_detected!("avx512f");
        let vbmi = is_x86_feature_detected!("avx512vbmi");
        let variants = [avx.then_some(false), (avx && vbmi).then_some(true)];
        for use_vbmi in variants.into_iter().flatten() {
            let kernel = ReadHasher::eight_kernel(use_vbmi);
            let mut x = 123u32;
            let data: Vec<_> = (0..8 * 640)
                .map(|_| {
                    x = x.wrapping_mul(1664525).wrapping_add(1013904223);
                    b"ACGTacgtUu"[(x >> 16) as usize % 10]
                })
                .collect();
            for k in [1, 31, 32, 33, 65] {
                let h = ReadHasher::new(k).unwrap();
                for steps in 505..=512 {
                    let reads: [&[u8]; 8] =
                        std::array::from_fn(|i| &data[i * 640..i * 640 + k as usize + steps]);
                    let mut expected = [[0; 8]; MAX_STEPS + 1];
                    for (i, r) in reads.iter().enumerate() {
                        h.hash_one(i, r, &mut |lane, p, hash| expected[p][lane] = hash);
                    }
                    let mut actual = [[0; 8]; MAX_STEPS + 1];
                    // SAFETY: variants includes only kernels supported here.
                    unsafe { kernel(&h, reads, &mut actual) };
                    assert_eq!(actual[..=steps], expected[..=steps]);
                }
            }
        }
    }
}
