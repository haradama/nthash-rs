use super::{base_forward_hash, base_reverse_hash, ReadHasher, MAX_STEPS};

impl ReadHasher {
    #[target_feature(enable = "neon")]
    pub(super) unsafe fn hash_two(
        &self,
        reads: [&[u8]; 2],
        hashes: &mut [[u64; 2]; MAX_STEPS + 1],
    ) {
        use crate::tables::sror;
        use std::arch::aarch64::*;
        use std::mem::transmute;
        let k = self.k as usize;
        let steps = reads[0].len() - k;
        // SAFETY: both types represent two 64-bit lanes with no invalid bits.
        let vector = |a| unsafe { transmute::<[u64; 2], uint64x2_t>(a) };
        let lanes = |v| unsafe { transmute::<uint64x2_t, [u64; 2]>(v) };
        let mut fw = vector(reads.map(|r| base_forward_hash(r, self.k)));
        let mut rv = vector(reads.map(|r| base_reverse_hash(r, self.k)));
        hashes[0] = lanes(vaddq_u64(fw, rv));
        let table = |[a, b, c, d]: [u64; 4]| {
            uint8x16x2_t(
                vreinterpretq_u8_u64(vector([a, b])),
                vreinterpretq_u8_u64(vector([c, d])),
            )
        };
        let c = &self.consts;
        let out_f = table(c.srolk);
        let in_f = table(c.seed);
        let out_r = table(c.seed_rc.map(sror));
        let in_r = table(c.srolk_rc.map(sror));
        for pos in (0..steps).step_by(8) {
            let count = (steps - pos).min(8);
            let offset = pos + count - 8;
            let load = |i: usize| {
                let bytes =
                    vector(reads.map(|r| u64::from_le_bytes(r[i..i + 8].try_into().unwrap())));
                vshlq_u64(bytes, vdupq_n_s64((count as i64 - 8) * 8))
            };
            let mut out = load(offset);
            let mut inc = load(offset + k);
            for row in &mut hashes[pos + 1..=pos + count] {
                // TBL selects bytes. Expand each base code to the eight
                // consecutive byte offsets of its u64 entry.
                let index = |v| {
                    let code = vandq_u64(vshlq_n_u64::<2>(v), vdupq_n_u64(24));
                    let repeated = vqtbl1q_u8(
                        vreinterpretq_u8_u64(code),
                        vreinterpretq_u8_u64(vector([0, 0x0808080808080808])),
                    );
                    vorrq_u8(
                        repeated,
                        vreinterpretq_u8_u64(vdupq_n_u64(0x0706050403020100)),
                    )
                };
                let a = index(out);
                let b = index(inc);
                let correction =
                    |x, y| vreinterpretq_u64_u8(veorq_u8(vqtbl2q_u8(x, a), vqtbl2q_u8(y, b)));
                let cf = correction(out_f, in_f);
                let cr = correction(out_r, in_r);
                out = vshrq_n_u64::<8>(out);
                inc = vshrq_n_u64::<8>(inc);
                let left = vbslq_u64(
                    vdupq_n_u64(1 | (1 << 33)),
                    vbslq_u64(vdupq_n_u64(1), vshrq_n_u64::<32>(fw), vshrq_n_u64::<30>(fw)),
                    vshlq_n_u64::<1>(fw),
                );
                let right = vbslq_u64(
                    vdupq_n_u64((1 << 63) | (1 << 32)),
                    vbslq_u64(
                        vdupq_n_u64(1 << 63),
                        vshlq_n_u64::<30>(rv),
                        vshlq_n_u64::<32>(rv),
                    ),
                    vshrq_n_u64::<1>(rv),
                );
                fw = veorq_u64(left, cf);
                rv = veorq_u64(right, cr);
                *row = lanes(vaddq_u64(fw, rv));
            }
        }
    }
}
