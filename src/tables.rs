//! Low‑level **split‑rotate** primitives for ntHash.
//!
//! This module implements the core bit‑twiddling operations used by all
//! ntHash variants.  The **split‑rotate** (`srol` / `sror`) operations rotate
//! a 64‑bit word in two independent halves (33 bits + 31 bits) to preserve
//! strand‑symmetry properties.  We also provide a lookup‑based variant
//! (`srol_table`) that applies a split‑rotate to a pre‑seeded constant
//! (A/C/G/T/N) and supports arbitrary rotation distances without branches.
//!
//! On top of those primitives sit the per-`k` constant tables the hashers roll
//! with: [`RollConsts`] for input gated to valid bases, and [`build_srol_k`]
//! for input that may contain arbitrary bytes.

use crate::constants::{ASCII_SIZE, CP_OFF, MS_TAB_31L, MS_TAB_33R, SEED_TAB};

/// Period of [`srol_table`] in its rotation argument: the two halves rotate
/// independently with the lengths of their tables, which are coprime, so the
/// pair repeats after the product of those lengths.
pub const SROL_PERIOD: u32 = (MS_TAB_31L[0].len() * MS_TAB_33R[0].len()) as u32;

/// One‑bit split‑rotate left (33 + 31 bit halves).
///
/// Conceptually, the 64‑bit word is split into:
/// - a 33‑bit "upper" half (bits 32–63)
/// - a 31‑bit "lower" half (bits 0–30)
///
/// Each half is rotated left by one bit, exchanging carry bits:
/// - bit 63 ➔ bit 33 (upper ➔ lower)
/// - bit 32 ➔ bit 0  (lower ➔ upper)
///
/// This preserves the strand‑symmetry invariants important to ntHash.
#[inline(always)]
pub const fn srol(x: u64) -> u64 {
    // extract the wrap bits from each half
    let m = ((x & 0x8000_0000_0000_0000) >> 30)   // bit 63 ➔ bit 33
          | ((x & 0x0000_0001_0000_0000) >> 32); // bit 32 ➔ bit 0
                                                 // shift left and re‑insert those bits
    ((x << 1) & 0xFFFF_FFFD_FFFF_FFFF) | m
}

/// Arbitrary‑distance split‑rotate left (0 ≤ d < 64).
///
/// This implements `d` repeated one‑bit split‑rotates efficiently:
/// 1. Perform a full 64‑bit rotate left by `d`.
/// 2. "Unscramble" any bits that crossed the 33/31 boundary to match
///    the effect of split‑rotating each half independently.
#[inline(always)]
pub const fn srol_n(x: u64, d: u32) -> u64 {
    if d == 0 {
        return x;
    }
    // full rotate
    let v = x.rotate_left(d);
    // detect bits that straddle the 33/31 boundary
    let y = (v ^ (v >> 33)) & (!0u64 >> (64 - d));
    // correct their placement
    v ^ (y | (y << 33))
}

/// One‑bit split‑rotate right (33 + 31 bit halves).
///
/// Inverse of [`srol`].  Rotates each half right by one bit, exchanging:
/// - bit 33 ➔ bit 63
/// - bit 0  ➔ bit 32
#[inline(always)]
pub const fn sror(x: u64) -> u64 {
    // extract wrap bits for right rotation
    let m = ((x & 0x0000_0002_0000_0000) << 30)   // bit 33 ➔ bit 63
          | ((x & 0x0000_0000_0000_0001) << 32); // bit 0  ➔ bit 32
    ((x >> 1) & 0xFFFF_FFFE_FFFF_FFFF) | m
}

/// Lookup‑based split‑rotate left.
///
/// Applies a split‑rotate of distance `d` to the 64‑bit seed constant for
/// nucleotide `c` (A,C,G,T,N).  Internally indexes two pre‑computed tables:
/// - `MS_TAB_31L[c][d % 31]` for the 31‑bit lower half
/// - `MS_TAB_33R[c][d % 33]` for the 33‑bit upper half
///
/// This avoids any runtime loops or branching in the hot path.
#[inline(always)]
pub fn srol_table(c: u8, d: u32) -> u64 {
    let tab31 = MS_TAB_31L[c as usize];
    let tab33 = MS_TAB_33R[c as usize];
    tab31[d as usize % tab31.len()] | tab33[d as usize % tab33.len()]
}

/// Precompute `srol_table(c, k)` for every byte value `c`.
///
/// Used by [`BlindNtHash`](crate::blind), which — unlike [`NtHash`](crate::kmer)
/// — does not skip ambiguous bases: it hashes whatever it is fed, and the
/// reference defines an `N` (or any other non-base byte) as a zero
/// contribution. A full byte-indexed table preserves that, where
/// [`RollConsts`] (which folds `N` onto `G`) cannot.
///
/// Only bytes with a non-zero seed are computed. Every other byte selects the
/// all-zero `N` tables, so its entry stays `0`, which is exactly
/// `srol_table(c, k)` for it.
pub fn build_srol_k(k: u16) -> Box<[u64; ASCII_SIZE]> {
    let d = k as u32;
    let mut t = Box::new([0u64; ASCII_SIZE]);
    // Each seed is shared by both cases and its complement's masked index.
    for (base, complement) in [(b'A', b'T'), (b'C', b'G'), (b'G', b'C'), (b'T', b'A')] {
        let value = srol_table(base, d);
        t[base as usize] = value;
        t[base.to_ascii_lowercase() as usize] = value;
        t[(complement & CP_OFF) as usize] = value;
    }
    t[b'U' as usize] = t[b'T' as usize];
    t[b'u' as usize] = t[b'T' as usize];
    t[(b'U' & CP_OFF) as usize] = t[(b'T' & CP_OFF) as usize];
    debug_assert!(
        (0..ASCII_SIZE).all(|c| t[c] == srol_table(c as u8, d)),
        "rolling table differs from srol_table"
    );
    t
}

/// Branchless 2-bit base code: folds A/C/G/T (and lowercase / RNA `U`) to
/// `0..3`. Non-ACGT bytes are out of contract (callers gate on `N` first), so
/// their code is unspecified — in particular `N` folds onto `G`, so this must
/// not be used on inputs that may contain ambiguous bases.
///
/// The grouping matches the lookup tables exactly — `a`/`A` share a code and a
/// seed, `t`/`T`/`u`/`U` share a code — so selecting a constant by code is
/// identical to indexing `SEED_TAB`/`srol_table` by the raw byte for every
/// in-contract base.
#[inline(always)]
pub fn base_code(b: u8) -> usize {
    ((b >> 1) & 3) as usize
}

/// Per-base rolling constants for a fixed `k`, indexed by [`base_code`].
///
/// Input gated to valid bases has one distinct contribution per nucleotide, so
/// each table holds one constant per 2-bit code instead of one per byte value
/// as [`build_srol_k`] does. That keeps the constants small enough to live
/// inline in the hasher — no heap allocation, which matters when a fresh
/// hasher is built per short read.
///
/// The forward roll additionally gets *merged* tables (`next_fwd` /
/// `next_rev`), indexed by [`roll_index`](Self::roll_index) with one entry per
/// (outgoing, incoming) pair, that fold both contributions into a single
/// lookup and XOR per strand. The per-base tables remain for the backward roll.
#[derive(Clone)]
pub struct RollConsts {
    /// `SEED_TAB[base]` — forward incoming contribution.
    pub seed: [u64; 4],
    /// `srol_table(base, k)` — forward outgoing contribution.
    pub srolk: [u64; 4],
    /// `srol_table(base & CP_OFF, k)` — reverse incoming contribution.
    pub srolk_rc: [u64; 4],
    /// `SEED_TAB[base & CP_OFF]` — reverse outgoing contribution.
    pub seed_rc: [u64; 4],
    /// `seed[in] ^ srolk[out]` — the whole forward-strand correction of one
    /// forward roll: `fwd' = srol(fwd) ^ next_fwd[roll_index(out, in)]`.
    pub next_fwd: [u64; 16],
    /// `sror(srolk_rc[in] ^ seed_rc[out])` — the whole reverse-strand
    /// correction of one forward roll. `sror` is linear over XOR, so
    /// `sror(rev ^ x) == sror(rev) ^ sror(x)` and the rotated correction can be
    /// precomputed: `rev' = sror(rev) ^ next_rev[roll_index(out, in)]`.
    pub next_rev: [u64; 16],
}

impl RollConsts {
    /// Precompute the per-base constants for k-mer length `k`.
    pub fn new(k: u16) -> Self {
        let mut c = RollConsts {
            seed: [0; 4],
            srolk: [0; 4],
            srolk_rc: [0; 4],
            seed_rc: [0; 4],
            next_fwd: [0; 16],
            next_rev: [0; 16],
        };
        for &b in b"ACGT" {
            let i = base_code(b);
            c.seed[i] = SEED_TAB[b as usize];
            c.srolk[i] = srol_table(b, k as u32);
            c.srolk_rc[i] = srol_table(b & CP_OFF, k as u32);
            c.seed_rc[i] = SEED_TAB[(b & CP_OFF) as usize];
        }
        for out in 0..4 {
            for inc in 0..4 {
                let i = out << 2 | inc;
                c.next_fwd[i] = c.seed[inc] ^ c.srolk[out];
                c.next_rev[i] = sror(c.srolk_rc[inc] ^ c.seed_rc[out]);
            }
        }
        c
    }

    /// Index into `next_fwd` / `next_rev` for a forward roll that drops
    /// `char_out` and takes in `char_in` (both in-contract A/C/G/T bases).
    #[inline(always)]
    pub fn roll_index(char_out: u8, char_in: u8) -> usize {
        base_code(char_out) << 2 | base_code(char_in)
    }

    /// Roll the forward/reverse strand hashes one base forward.
    #[inline(always)]
    pub fn roll(&self, fwd: u64, rev: u64, char_out: u8, char_in: u8) -> (u64, u64) {
        let i = Self::roll_index(char_out, char_in);
        (srol(fwd) ^ self.next_fwd[i], sror(rev) ^ self.next_rev[i])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn blind_table_matches_every_byte_over_one_period() {
        for k in 1..=SROL_PERIOD {
            let table = build_srol_k(k as u16);
            for (byte, &value) in table.iter().enumerate() {
                assert_eq!(value, srol_table(byte as u8, k), "k={k}, byte={byte}");
            }
        }
    }

    #[test]
    fn srol_boundaries() {
        // Case 1: all zeros -> zero
        assert_eq!(srol(0x0000_0000_0000_0000), 0x0000_0000_0000_0000);
        // Case 2: LSB only -> shifts to bit 1
        assert_eq!(srol(0x0000_0000_0000_0001), 0x0000_0000_0000_0002);
        // Case 3: bit 1 only -> shifts to bit 2
        assert_eq!(srol(0x0000_0000_0000_0002), 0x0000_0000_0000_0004);
        // Case 4: lower 32 bits all ones -> verify mask clears bit 32 and shifts rest
        assert_eq!(srol(0x0000_0000_FFFF_FFFF), 0x0000_0001_FFFF_FFFE);
        // Case 5: bit 32 only -> should wrap into LSB
        assert_eq!(srol(0x0000_0001_0000_0000), 0x0000_0000_0000_0001);
        // Case 6: bit 33 only -> normal left shift to bit 34
        assert_eq!(srol(0x0000_0002_0000_0000), 0x0000_0004_0000_0000);
        // Case 7: bits 0–62 all ones, bit 63 zero -> shifts and wrap LSB
        assert_eq!(srol(0x7FFF_FFFF_FFFF_FFFF), 0xFFFF_FFFD_FFFF_FFFF);
        // Case 8: bit 63 only -> should wrap into bit 33
        assert_eq!(srol(0x8000_0000_0000_0000), 0x0000_0002_0000_0000);
        // Case 9: bits 63, 32, 0 -> test combined wraps and shift
        assert_eq!(srol(0x8000_0001_0000_0001), 0x0000_0002_0000_0003);
        // Case 10: all ones -> rotates to all ones
        assert_eq!(srol(0xFFFF_FFFF_FFFF_FFFF), 0xFFFF_FFFF_FFFF_FFFF);
        // Case 11: random intermediate value
        assert_eq!(srol(0x0123456789ABCDEF), 0x0246_8ACD_1357_9BDF);
    }

    #[test]
    fn srol_n_boundaries() {
        // Representative x values for boundary testing:
        // Zero case:               0x0000_0000_0000_0000  // all bits zero
        // LSB only:                0x0000_0000_0000_0001  // only bit 0 set
        // Lower 32 bits all ones:  0x0000_0000_FFFF_FFFF  // bits 0–31 all set
        // Upper 32 bits all ones:  0xFFFF_FFFF_0000_0000  // bits 32–63 all set
        // Bit 32 only:             0x0000_0001_0000_0000  // 33‑bit split lower edge
        // Bit 33 only:             0x0000_0002_0000_0000  // 33‑bit split upper edge
        // MSB only:                0x8000_0000_0000_0000  // only most significant bit set
        // Random pattern:          0x0123_4567_89AB_CDEF  // generic mixed‐bit pattern
        //
        // Representative rotation distances (d):
        // d = 0:  no rotation (identity)
        // d = 1:  minimal 1‑bit rotate
        // d = 32: half‑word boundary rotate
        // d = 33: boundary + 1 rotate
        // d = 63: maximal rotate (equivalent to 1‑bit right rotate)

        // PICT-generated (x, d) → expected
        assert_eq!(srol_n(0x0000_0000_FFFF_FFFF, 1), 0x0000_0001_FFFF_FFFE);
        assert_eq!(srol_n(0x0000_0000_0000_0000, 32), 0x0000_0000_0000_0000);
        assert_eq!(srol_n(0xFFFF_FFFF_0000_0000, 32), 0xFFFF_FFFE_0000_0000);
        assert_eq!(srol_n(0x0000_0000_0000_0001, 0), 0x0000_0000_0000_0001);
        assert_eq!(srol_n(0x0000_0002_0000_0000, 33), 0x0000_0008_0000_0000);
        assert_eq!(srol_n(0x0000_0001_0000_0000, 63), 0x0000_0000_0000_0000);
        assert_eq!(srol_n(0x8000_0000_0000_0000, 63), 0x0000_0000_2000_0000);
        assert_eq!(srol_n(0x0000_0000_FFFF_FFFF, 33), 0x0000_0002_7FFF_FFFF);
        assert_eq!(srol_n(0x0123_4567_89AB_CDEF, 0), 0x0123_4567_89AB_CDEF);
        assert_eq!(srol_n(0x0000_0000_0000_0001, 1), 0x0000_0000_0000_0002);
        assert_eq!(srol_n(0x0000_0002_0000_0000, 0), 0x0000_0002_0000_0000);
        assert_eq!(srol_n(0xFFFF_FFFF_0000_0000, 33), 0xFFFF_FFFC_0000_0000);
        assert_eq!(srol_n(0xFFFF_FFFF_0000_0000, 0), 0xFFFF_FFFF_0000_0000);
        assert_eq!(srol_n(0x0000_0000_0000_0000, 0), 0x0000_0000_0000_0000);
        assert_eq!(srol_n(0x0000_0000_FFFF_FFFF, 63), 0xFFFF_FFFE_4000_0000);
        assert_eq!(srol_n(0x8000_0000_0000_0000, 32), 0x0000_0000_0000_0000);
        assert_eq!(srol_n(0x0123_4567_89AB_CDEF, 63), 0x892A_4D4C_4048_D159);
        assert_eq!(srol_n(0x0000_0000_0000_0000, 63), 0x0000_0000_0000_0000);
        assert_eq!(srol_n(0xFFFF_FFFF_0000_0000, 1), 0xFFFF_FFFE_0000_0001);
        assert_eq!(srol_n(0x0000_0000_0000_0001, 63), 0x0000_0000_4000_0000);
        assert_eq!(srol_n(0x8000_0000_0000_0000, 1), 0x0000_0002_0000_0000);
        assert_eq!(srol_n(0x0000_0002_0000_0000, 63), 0x0000_0000_0000_0000);
        assert_eq!(srol_n(0x0000_0000_0000_0001, 33), 0x0000_0000_0000_0001);
        assert_eq!(srol_n(0x0000_0000_0000_0001, 32), 0x0000_0001_0000_0000);
        assert_eq!(srol_n(0x0000_0000_0000_0000, 33), 0x0000_0000_0000_0000);
        assert_eq!(srol_n(0x0000_0001_0000_0000, 0), 0x0000_0001_0000_0000);
        assert_eq!(srol_n(0x0000_0002_0000_0000, 1), 0x0000_0004_0000_0000);
        assert_eq!(srol_n(0x0000_0001_0000_0000, 1), 0x0000_0000_0000_0001);
        assert_eq!(srol_n(0x8000_0000_0000_0000, 33), 0x0000_0000_0000_0000);
        assert_eq!(srol_n(0x0000_0001_0000_0000, 33), 0x0000_0004_0000_0000);
        assert_eq!(srol_n(0x0000_0000_FFFF_FFFF, 0), 0x0000_0000_FFFF_FFFF);
        assert_eq!(srol_n(0x0123_4567_89AB_CDEF, 1), 0x0246_8ACD_1357_9BDF);
        assert_eq!(srol_n(0x0123_4567_89AB_CDEF, 33), 0x048D_159E_09AB_CDEF);
        assert_eq!(srol_n(0x0000_0001_0000_0000, 32), 0x0000_0002_0000_0000);
        assert_eq!(srol_n(0x0123_4567_89AB_CDEF, 32), 0x0246_8ACF_44D5_E6F7);
        assert_eq!(srol_n(0x0000_0000_0000_0000, 1), 0x0000_0000_0000_0000);
        assert_eq!(srol_n(0xFFFF_FFFF_0000_0000, 63), 0x0000_0000_3FFF_FFFF);
        assert_eq!(srol_n(0x0000_0002_0000_0000, 32), 0x0000_0004_0000_0000);
        assert_eq!(srol_n(0x8000_0000_0000_0000, 0), 0x8000_0000_0000_0000);
        assert_eq!(srol_n(0x0000_0000_FFFF_FFFF, 32), 0x0000_0001_7FFF_FFFF);
    }

    #[test]
    fn sror_boundaries() {
        // Case 1: all zeros → zero
        assert_eq!(sror(0x0000_0000_0000_0000), 0x0000_0000_0000_0000);
        // Cas_eq!e 2: bit 0 only → moves into bit 32
        assert_eq!(sror(0x0000_0000_0000_0001), 0x0000_0001_0000_0000);
        // Cas_eq!e 3: bit 1 only → shifts into bit 0
        assert_eq!(sror(0x0000_0000_0000_0002), 0x0000_0000_0000_0001);
        // Cas_eq!e 4: lower 32 bits all ones
        assert_eq!(sror(0x0000_0000_FFFF_FFFF), 0x0000_0001_7FFF_FFFF);
        // Cas_eq!e 5: bit 32 only → shifts into bit 31
        assert_eq!(sror(0x0000_0001_0000_0000), 0x0000_0000_8000_0000);
        // Cas_eq!e 6: bit 33 only → wraps into bit 63
        assert_eq!(sror(0x0000_0002_0000_0000), 0x8000_0000_0000_0000);
        // Cas_eq!e 7: bits 0–62 all ones, bit 63 = 0
        assert_eq!(sror(0x7FFF_FFFF_FFFF_FFFF), 0xBFFF_FFFF_FFFF_FFFF);
        // Cas_eq!e 8: bit 63 only → shifts into bit 62
        assert_eq!(sror(0x8000_0000_0000_0000), 0x4000_0000_0000_0000);
        // Cas_eq!e 9: bits 63, 32, and 0 all set
        assert_eq!(sror(0x8000_0001_0000_0001), 0x4000_0001_8000_0000);
        // Cas_eq!e 10: all bits one → remains all ones
        assert_eq!(sror(0xFFFF_FFFF_FFFF_FFFF), 0xFFFF_FFFF_FFFF_FFFF);
        // Cas_eq!e 11: random intermediate
        // x =_eq! 0x0123_4567_89AB_CDEF → expect 0x8091_A2B3_C4D5_E6F7
        assert_eq!(sror(0x0123_4567_89AB_CDEF), 0x8091_A2B3_C4D5_E6F7);
    }

    #[test]
    fn srol_table_boundaries() {
        // Representative parameters for srol_table boundary testing:
        // Parameter c (table index):
        //   0  (N default)  – seed table for ambiguous base 'N'
        //   1  (T)          – seed table for base 'T'
        //   3  (G)          – seed table for base 'G'
        //   4  (A)          – seed table for base 'A' (4th entry in ASCII mapping)
        //   7  (C)          – seed table for base 'C'
        //
        // Parameter d (rotation count):
        //   0   (no‑op)     – no rotation, direct table lookup
        //   1   (minimal)   – single‑bit rotate
        //   30  (pre‑wrap)  – last valid index in 31‑length table (d < 31)
        //   31  (wrap‑31L)  – wraps A31L (31 % 31 == 0)
        //   32  (wrap+in‑33)– A31L wraps (32 % 31 == 1), A33R still in bounds (32 < 33)
        //   33  (both wrap) – wraps both tables (33 % 31 == 2, 33 % 33 == 0)
        //   64  (large)     – large rotation to force multi‑wrap behavior

        // PICT-generated (c, d) → expected
        assert_eq!(srol_table(0, 0), 0x0000_0000_0000_0000);
        assert_eq!(srol_table(3, 32), 0x4064_7DA0_412B_9192);
        assert_eq!(srol_table(4, 0), 0x3C8B_FBB3_95C6_0474);
        assert_eq!(srol_table(1, 0), 0x2955_49F5_4BE2_4456);
        assert_eq!(srol_table(7, 1), 0x6327_8308_C540_5699);
        assert_eq!(srol_table(1, 33), 0xA555_27D1_4BE2_4456);
        assert_eq!(srol_table(4, 33), 0xF22F_EEC9_95C6_0474);
        assert_eq!(srol_table(4, 30), 0x9E45_FDD9_32B8_C08E);
        assert_eq!(srol_table(0, 1), 0x0000_0000_0000_0000);
        assert_eq!(srol_table(0, 31), 0x0000_0000_0000_0000);
        assert_eq!(srol_table(7, 33), 0xC64F_0611_62A0_2B4C);
        assert_eq!(srol_table(1, 64), 0xA555_27D1_52F8_9115);
        assert_eq!(srol_table(1, 31), 0x2955_49F5_52F8_9115);
        assert_eq!(srol_table(0, 32), 0x0000_0000_0000_0000);
        assert_eq!(srol_table(3, 64), 0x80C8_FB40_2095_C8C9);
        assert_eq!(srol_table(7, 30), 0x18C9_E0C3_2C54_0569);
        assert_eq!(srol_table(7, 0), 0x3193_C185_62A0_2B4C);
        assert_eq!(srol_table(1, 1), 0x52AA_93E8_97C4_88AD);
        assert_eq!(srol_table(3, 0), 0x2032_3ED0_8257_2324);
        assert_eq!(srol_table(4, 64), 0xF22F_EEC8_6571_811D);
        assert_eq!(srol_table(4, 31), 0x3C8B_FBB2_6571_811D);
        assert_eq!(srol_table(3, 33), 0x80C8_FB40_8257_2324);
        assert_eq!(srol_table(0, 30), 0x0000_0000_0000_0000);
        assert_eq!(srol_table(0, 64), 0x0000_0000_0000_0000);
        assert_eq!(srol_table(7, 31), 0x3193_C184_58A8_0AD3);
        assert_eq!(srol_table(4, 1), 0x7917_F765_2B8C_08E9);
        assert_eq!(srol_table(3, 31), 0x2032_3ED0_2095_C8C9);
        assert_eq!(srol_table(1, 30), 0x14AA_A4FB_A97C_488A);
        assert_eq!(srol_table(1, 32), 0x52AA_93E8_A5F1_222B);
        assert_eq!(srol_table(7, 32), 0x6327_8308_B150_15A6);
        assert_eq!(srol_table(3, 1), 0x4064_7DA1_04AE_4648);
        assert_eq!(srol_table(7, 64), 0xC64F_0610_58A8_0AD3);
        assert_eq!(srol_table(4, 32), 0x7917_F764_CAE3_023A);
        assert_eq!(srol_table(3, 30), 0x1019_1F69_104A_E464);
        assert_eq!(srol_table(0, 33), 0x0000_0000_0000_0000);
    }

    /// The merged forward-roll tables must reproduce the textbook per-base
    /// update for every (outgoing, incoming) base pair, in either case.
    #[test]
    fn merged_roll_matches_per_base_update() {
        for k in [1u16, 4, 31, 32, 33, 64, 1023, 1024] {
            let c = RollConsts::new(k);
            let (fwd, rev) = (0x0123_4567_89AB_CDEF_u64, 0xFEDC_BA98_7654_3210_u64);
            // Every base that passes the hashers' `N` gate (`SEED_TAB != SEED_N`).
            for &out in b"ACGTUacgtu" {
                for &inc in b"ACGTUacgtu" {
                    let want_fwd = srol(fwd) ^ SEED_TAB[inc as usize] ^ srol_table(out, k as u32);
                    let want_rev = sror(
                        rev ^ srol_table(inc & CP_OFF, k as u32)
                            ^ SEED_TAB[(out & CP_OFF) as usize],
                    );
                    assert_eq!(c.roll(fwd, rev, out, inc), (want_fwd, want_rev), "k={k}");
                }
            }
        }
    }

    /// `SROL_PERIOD` is the period of `srol_table` in its rotation argument,
    /// and no proper divisor of it is.
    #[test]
    fn srol_table_period() {
        for &c in b"ACGT" {
            for d in 0..SROL_PERIOD {
                assert_eq!(srol_table(c, d), srol_table(c, d + SROL_PERIOD));
            }
            for p in (1..SROL_PERIOD).filter(|&p| SROL_PERIOD.is_multiple_of(p)) {
                assert!((0..p).any(|d| srol_table(c, d) != srol_table(c, d + p)));
            }
        }
    }

    /// `srol` followed by `sror` repeatedly should restore the original value.
    #[test]
    fn srol_and_sror_inverse() {
        let mut x = 0xDEADBEEF_DEADBEEF_u64;
        for _ in 0..128 {
            x = srol(x);
            x = sror(x);
        }
        assert_eq!(x, 0xDEADBEEF_DEADBEEF);
    }
}
