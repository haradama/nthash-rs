//! **Spaced-seed ntHash** for *non-contiguous* k‑mers.
//!
//! **`SeedNtHash` computes hashes using spaced seeds**, where only selected
//! positions in the k‑mer are considered (“care sites”). Several seeds can be
//! hashed at once, each yielding `num_hashes` values per window.
//!
//! Windows are **rolled**, not recomputed: sliding by one base only changes the
//! care membership at the *run boundaries* of the mask, so the per-window cost
//! is O(#care-runs). Seeds whose mask is too scattered for that to pay off fall
//! back to an O(#care) recompute, chosen per seed.
//!
//! [`SeedNtHashIter::for_each_hash`] can instead hash blocks of 64 windows
//! independently with AVX-512F, AVX2 or little-endian AArch64 NEON (detected
//! at run time), for up to 32 masks and `k` up to 512. It keeps rolling when
//! the masks have few run boundaries relative to their care sites.
//!
//! The per-seed lookup tables depend only on the masks and `k`, never on the
//! sequence. They live in [`SpacedSeeds`], which can be built once and shared
//! by any number of hashers via [`SeedNtHash::with_seeds`] — the right shape
//! when hashing many short reads with the same seeds.
//!
//! Bit-level operations are delegated to `tables`, `constants`, and
//! `util::extend_hashes` for efficient hash computation.
//!
//! A Rust‑idiomatic **builder + iterator** (`SeedNtHashBuilder` / `SeedNtHashIter`)
//! provides ergonomic traversal over valid k‑mers.

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little")
))]
mod simd;

use crate::{
    constants::{ASCII_SIZE, CP_OFF, SEED_A, SEED_C, SEED_G, SEED_T, SEED_TAB},
    tables::{srol, srol_table, sror, SROL_PERIOD},
    util::{canonical, extend_hashes},
    NtHashError, Result,
};

/// Parses a spaced-seed mask string composed of '0' and '1' characters
/// into a list of indices indicating which positions should be used ("care positions").
///
/// # Errors
/// Returns an error if the mask length does not match `k`, or contains characters other than '0' or '1'.
fn parse_seed_string(mask: &str, k: u16) -> Result<Vec<usize>> {
    if mask.len() != k as usize {
        return Err(NtHashError::InvalidMaskLength {
            mask_len: mask.len(),
            k,
        });
    }
    if !mask.bytes().all(|b| b == b'0' || b == b'1') {
        return Err(NtHashError::InvalidMask);
    }
    Ok(mask
        .bytes()
        .enumerate()
        .filter_map(|(i, b)| if b == b'1' { Some(i) } else { None })
        .collect())
}

// Each strand has four distinct seeds plus zero. Decode them independently:
// even an invalid byte may have a nonzero masked reverse contribution.
#[derive(Clone, Copy, PartialEq)]
#[repr(u8)]
enum Code {
    A,
    C,
    G,
    T,
    Invalid,
}

const fn code(byte: usize) -> Code {
    match SEED_TAB[byte] {
        SEED_A => Code::A,
        SEED_C => Code::C,
        SEED_G => Code::G,
        SEED_T => Code::T,
        _ => Code::Invalid,
    }
}

const CODES: [(Code, Code); ASCII_SIZE] = {
    let mut codes = [(Code::Invalid, Code::Invalid); ASCII_SIZE];
    let mut i = 0;
    while i < ASCII_SIZE {
        codes[i] = (code(i), code(i & CP_OFF as usize));
        i += 1;
    }
    codes
};

/// One care site or run boundary. The offset and both lookup tables are
/// stored together, with no separate allocation per boundary.
struct Site {
    off: usize,
    fwd: [u64; 5],
    rev: [u64; 5],
}

impl Site {
    fn new(off: usize, d_fwd: u32, d_rev: u32) -> Self {
        let rotated = |d| (*b"ACGTN").map(|b| srol_table(b, d));
        Self {
            off,
            fwd: rotated(d_fwd),
            rev: rotated(d_rev),
        }
    }

    #[inline]
    fn contribution(&self, byte: u8) -> (u64, u64, usize) {
        let (f, r) = CODES[byte as usize];
        (
            self.fwd[f as usize],
            self.rev[r as usize],
            usize::from(f == Code::Invalid),
        )
    }
}

/// Recompute from all care sites at initialization or for scattered seeds.
/// Rolling uses only the two boundaries of each contiguous run.
struct SeedTab {
    care: Vec<Site>,
    left: Vec<Site>,
    right: Vec<Site>,
    rollable: bool,
}

/// Precompute the recompute and roll tables for one seed's care positions,
/// which must be strictly increasing and `< k`.
fn build_seed_tab(care: Vec<usize>, k: usize) -> SeedTab {
    // Run boundaries: a forward slide turns `srol(fwd)`/`sror(rev)` of the old
    // hash into the new hash, except at care positions whose neighbour on one
    // side is *not* a care position — there the contribution must be corrected.
    // `srol_table` is periodic in its rotation argument, so the rotation of
    // `p - 1` at `p == 0` (i.e. −1) is taken modulo that period.
    // Each contiguous run needs two corrections. Decide before allocating
    // the boundary tables, since recomputed seeds never read them.
    let runs = || care.chunk_by(|a, b| *a + 1 == *b);
    let count = runs().count();
    let rollable = 2 * count < care.len();
    let mut left = Vec::new();
    let mut right = Vec::new();
    if rollable {
        left.reserve_exact(count);
        right.reserve_exact(count);
        for run in runs() {
            let start = run[0];
            let end = run[run.len() - 1];
            let d_rev = (start as i64 - 1).rem_euclid(SROL_PERIOD as i64) as u32;
            left.push(Site::new(start, (k - start) as u32, d_rev));
            right.push(Site::new(end, (k - 1 - end) as u32, end as u32));
        }
    }

    SeedTab {
        care: care
            .into_iter()
            .map(|p| Site::new(p, (k - 1 - p) as u32, p as u32))
            .collect(),
        left,
        right,
        rollable,
    }
}

impl SeedTab {
    /// Compute the state for the window at `pos` from scratch — the O(#care)
    /// path, used at init and for seeds where rolling doesn't pay.
    #[inline]
    fn recompute(&self, seq: &[u8], pos: usize) -> SeedState {
        let mut fwd = 0u64;
        let mut rev = 0u64;
        let mut n_invalid = 0usize;
        for site in &self.care {
            let (f, r, invalid) = site.contribution(seq[pos + site.off]);
            fwd ^= f;
            rev ^= r;
            n_invalid += invalid;
        }
        SeedState {
            fwd,
            rev,
            n_invalid,
        }
    }

    /// Roll the state `s` of the window at `pos` to the window at `pos + 1`,
    /// correcting only at the care pattern's run boundaries — the
    /// O(#boundaries) path.
    #[inline]
    fn roll(&self, seq: &[u8], pos: usize, s: SeedState) -> SeedState {
        let mut fwd = srol(s.fwd);
        let mut rev = sror(s.rev);
        let mut n_invalid = s.n_invalid;
        // Bases leaving the care coverage.
        for site in &self.left {
            let (f, r, invalid) = site.contribution(seq[pos + site.off]);
            fwd ^= f;
            rev ^= r;
            n_invalid -= invalid;
        }
        // Bases entering the care coverage.
        for site in &self.right {
            let (f, r, invalid) = site.contribution(seq[pos + 1 + site.off]);
            fwd ^= f;
            rev ^= r;
            n_invalid += invalid;
        }
        SeedState {
            fwd,
            rev,
            n_invalid,
        }
    }
}

/// A precompiled set of spaced seeds for a fixed `k`.
///
/// Each care site and rolling boundary stores five `u64` contributions per
/// strand (80 bytes total), plus its position. All seeds share a byte decoder.
/// Compile the seeds once and hand a reference to each hasher with
/// [`SeedNtHash::with_seeds`] (or [`SeedNtHashBuilder::seeds`]) to hash many
/// sequences without rebuilding them.
///
/// ```
/// use nthash_rs::seed::{SeedNtHash, SpacedSeeds};
/// # fn main() -> nthash_rs::Result<()> {
/// let seeds = SpacedSeeds::from_masks(&["110011", "101101"], 6)?;
/// for read in [&b"ACGTACGTAC"[..], &b"TTGACCATGA"[..]] {
///     let mut h = SeedNtHash::with_seeds(read, &seeds, 1, 0)?;
///     while h.roll() {
///         let _ = (h.pos(), h.hashes());
///     }
/// }
/// # Ok(()) }
/// ```
pub struct SpacedSeeds {
    k: u16,
    tabs: Vec<SeedTab>,
}

impl SpacedSeeds {
    /// Compile seeds from mask strings of length `k`, where `'1'` marks a care
    /// position and `'0'` a don't-care position.
    ///
    /// # Errors
    /// [`NtHashError::InvalidK`] if `k == 0`,
    /// [`NtHashError::InvalidMaskLength`] if a mask is not `k` characters long,
    /// or [`NtHashError::InvalidMask`] if it contains anything but `'0'`/`'1'`.
    pub fn from_masks<S: AsRef<str>>(masks: &[S], k: u16) -> Result<Self> {
        if k == 0 {
            return Err(NtHashError::InvalidK);
        }
        let tabs = masks
            .iter()
            .map(|m| parse_seed_string(m.as_ref(), k).map(|care| build_seed_tab(care, k as usize)))
            .collect::<Result<_>>()?;
        Ok(Self { k, tabs })
    }

    /// Compile seeds from pre-parsed care indices (one list per seed). The
    /// order of the indices does not matter and duplicates are ignored.
    ///
    /// # Errors
    /// [`NtHashError::InvalidK`] if `k == 0`, or
    /// [`NtHashError::InvalidCareIndex`] if an index is `>= k`.
    pub fn from_care_indices(seeds: Vec<Vec<usize>>, k: u16) -> Result<Self> {
        if k == 0 {
            return Err(NtHashError::InvalidK);
        }
        let tabs = seeds
            .into_iter()
            .map(|mut care| {
                if let Some(&index) = care.iter().find(|&&i| i >= k as usize) {
                    return Err(NtHashError::InvalidCareIndex { index, k });
                }
                // The tables assume a set of positions: a repeated index would
                // be XOR-ed in twice and counted twice as an ambiguous base.
                care.sort_unstable();
                care.dedup();
                Ok(build_seed_tab(care, k as usize))
            })
            .collect::<Result<_>>()?;
        Ok(Self { k, tabs })
    }

    /// The k‑mer span these seeds were compiled for.
    #[inline]
    pub fn k(&self) -> u16 {
        self.k
    }

    /// Number of seeds.
    #[inline]
    pub fn len(&self) -> usize {
        self.tabs.len()
    }

    /// Whether the set contains no seeds.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.tabs.is_empty()
    }
}

/// The seeds a hasher rolls with: compiled for this hasher alone, or borrowed
/// from the caller so the tables are shared across hashers.
enum SeedSet<'a> {
    Owned(SpacedSeeds),
    Shared(&'a SpacedSeeds),
}

impl SeedSet<'_> {
    #[inline(always)]
    fn tabs(&self) -> &[SeedTab] {
        match self {
            SeedSet::Owned(s) => &s.tabs,
            SeedSet::Shared(s) => &s.tabs,
        }
    }
}

/// Rolling state for one seed: its forward/reverse hashes for the current
/// window and how many of its care positions currently hold an ambiguous base.
#[derive(Clone, Copy)]
struct SeedState {
    fwd: u64,
    rev: u64,
    n_invalid: usize,
}

/// Rolling spaced-seed ntHash. Handles multiple seeds and multiple hashes per
/// k-mer, advancing between windows in O(#care-runs) rather than recomputing.
pub struct SeedNtHash<'a> {
    /// Input nucleotide sequence.
    seq: &'a [u8],
    /// k-mer span.
    k: usize,
    /// Number of hashes per seed.
    num_hashes: usize,
    /// Care indices + precomputed roll/recompute tables.
    seeds: SeedSet<'a>,
    /// Per-seed rolling hash state.
    state: Vec<SeedState>,
    /// Current position in the sequence.
    pos: usize,
    /// Hash results, flattened as `seeds × num_hashes`.
    hashes: Vec<u64>,
    /// Whether the starting window has been evaluated yet.
    initialized: bool,
}

impl<'a> SeedNtHash<'a> {
    /// Creates a new hasher from a sequence and spaced-seed masks.
    ///
    /// The masks are compiled for this hasher alone; to hash many sequences
    /// with the same seeds, compile them once with [`SpacedSeeds::from_masks`]
    /// and use [`with_seeds`](Self::with_seeds).
    ///
    /// `num_hashes_per_seed` is clamped to at least 1.
    ///
    /// # Errors
    /// Returns an error if `k` is zero, the sequence is too short, `start_pos`
    /// is out of range, or a mask is invalid.
    pub fn new<S: AsRef<str>>(
        seq: &'a [u8],
        seed_masks: &[S],
        num_hashes_per_seed: usize,
        k: u16,
        start_pos: usize,
    ) -> Result<Self> {
        Self::check_bounds(seq, k, start_pos)?;
        let seeds = SpacedSeeds::from_masks(seed_masks, k)?;
        Ok(Self::build(
            seq,
            SeedSet::Owned(seeds),
            num_hashes_per_seed,
            start_pos,
        ))
    }

    /// Alternative constructor using pre-parsed care indices (skips mask
    /// parsing). The order of the indices does not matter and duplicates are
    /// ignored.
    ///
    /// # Errors
    /// As [`new`](Self::new), with [`NtHashError::InvalidCareIndex`] for an
    /// index `>= k`.
    pub fn from_care_indices(
        seq: &'a [u8],
        seeds: Vec<Vec<usize>>,
        num_hashes_per_seed: usize,
        k: u16,
        start_pos: usize,
    ) -> Result<Self> {
        Self::check_bounds(seq, k, start_pos)?;
        let seeds = SpacedSeeds::from_care_indices(seeds, k)?;
        Ok(Self::build(
            seq,
            SeedSet::Owned(seeds),
            num_hashes_per_seed,
            start_pos,
        ))
    }

    /// Creates a hasher over `seq` that borrows precompiled `seeds`, skipping
    /// the table construction [`new`](Self::new) performs on every call. The
    /// k‑mer span is [`seeds.k()`](SpacedSeeds::k).
    ///
    /// # Errors
    /// Returns an error if the sequence is shorter than `k` or `start_pos` is
    /// out of range.
    pub fn with_seeds(
        seq: &'a [u8],
        seeds: &'a SpacedSeeds,
        num_hashes_per_seed: usize,
        start_pos: usize,
    ) -> Result<Self> {
        Self::check_bounds(seq, seeds.k, start_pos)?;
        Ok(Self::build(
            seq,
            SeedSet::Shared(seeds),
            num_hashes_per_seed,
            start_pos,
        ))
    }

    fn check_bounds(seq: &[u8], k: u16, start_pos: usize) -> Result<()> {
        if k == 0 {
            return Err(NtHashError::InvalidK);
        }
        let k_usz = k as usize;
        if seq.len() < k_usz {
            return Err(NtHashError::SequenceTooShort {
                seq_len: seq.len(),
                k,
            });
        }
        if start_pos > seq.len() - k_usz {
            return Err(NtHashError::PositionOutOfRange {
                pos: start_pos,
                seq_len: seq.len(),
            });
        }
        Ok(())
    }

    /// Assemble a hasher from validated parts.
    fn build(seq: &'a [u8], seeds: SeedSet<'a>, num_hashes: usize, pos: usize) -> Self {
        let num_hashes = num_hashes.max(1);
        let (num_seeds, k) = match &seeds {
            SeedSet::Owned(s) => (s.len(), s.k),
            SeedSet::Shared(s) => (s.len(), s.k),
        };
        Self {
            seq,
            k: k as usize,
            num_hashes,
            seeds,
            state: vec![
                SeedState {
                    fwd: 0,
                    rev: 0,
                    n_invalid: 0,
                };
                num_seeds
            ],
            pos,
            hashes: vec![0; num_seeds * num_hashes],
            initialized: false,
        }
    }

    /// Returns the current position in the sequence.
    #[inline(always)]
    pub fn pos(&self) -> usize {
        self.pos
    }

    /// Returns the current set of hash values, flattened seed by seed
    /// (`num_hashes` values each).
    #[inline(always)]
    pub fn hashes(&self) -> &[u64] {
        &self.hashes
    }

    /// Advances the iterator by one position.
    /// On first call, searches for the first valid k-mer (initialization).
    ///
    /// Windows containing an ambiguous base at a care position are **skipped**
    /// (the position advances to the next valid k-mer), matching the behaviour
    /// of the contiguous [`NtHash`](crate::kmer::NtHash). `false` is returned
    /// only when the end of the sequence is reached.
    ///
    /// This is the one place where the output differs from the C++ reference,
    /// whose handling of ambiguous bases under a spaced seed depends on where
    /// in the window the base sits. On input without ambiguous bases the two
    /// agree bit for bit.
    pub fn roll(&mut self) -> bool {
        let last = self.seq.len() - self.k;
        if !self.initialized {
            self.initialized = true;
            // Recompute the state for the starting window, then emit it if valid.
            let tabs = self.seeds.tabs();
            for (s, tab) in self.state.iter_mut().zip(tabs) {
                *s = tab.recompute(self.seq, self.pos);
            }
            if self.all_valid() {
                self.emit();
                return true;
            }
            // Otherwise fall through and roll forward to the first valid window.
        }
        while self.pos < last {
            if self.roll_step() {
                self.emit();
                return true;
            }
        }
        false // End of sequence
    }

    /// Whether every seed's current window is free of ambiguous care bases.
    #[inline(always)]
    fn all_valid(&self) -> bool {
        self.state.iter().all(|s| s.n_invalid == 0)
    }

    /// Advance every seed by one position, rolling or recomputing per seed.
    /// Return whether all updated states are valid.
    fn roll_step(&mut self) -> bool {
        let mut valid = true;
        let pos = self.pos;
        let tabs = self.seeds.tabs();
        for (s, tab) in self.state.iter_mut().zip(tabs) {
            *s = if tab.rollable {
                tab.roll(self.seq, pos, *s)
            } else {
                tab.recompute(self.seq, pos + 1)
            };
            // Even after an invalid seed, every other state must advance.
            valid &= s.n_invalid == 0;
        }
        self.pos = pos + 1;
        valid
    }

    /// Materialize the hash outputs for the current (valid) window.
    fn emit(&mut self) {
        if self.num_hashes == 1 {
            for (s, out) in self.state.iter().zip(&mut self.hashes) {
                *out = canonical(s.fwd, s.rev);
            }
            return;
        }
        for (s, out) in self
            .state
            .iter()
            .zip(self.hashes.chunks_exact_mut(self.num_hashes))
        {
            extend_hashes(s.fwd, s.rev, self.k as u32, out);
        }
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Builder + Iterator façade for ergonomic traversal of spaced-seed hashes
// ─────────────────────────────────────────────────────────────────────────────

/// Builder for creating a `SeedNtHashIter`, providing ergonomic configuration.
///
/// Example:
/// ```rust
/// use nthash_rs::{SeedNtHashBuilder, Result};
///
/// # fn main() -> Result<()> {
/// let seq   = b"ATCGTACGATGCATGCATGCTGACG";
/// let masks = vec!["000111", "010101"];
///
/// for (pos, hashes) in SeedNtHashBuilder::new(seq)
///                        .k(6)
///                        .masks(masks)
///                        .num_hashes(2)
///                        .finish()? {
///     println!("{pos:2}  {:016x}", hashes[0]);
/// }
/// # Ok(()) }
/// ```
pub struct SeedNtHashBuilder<'a> {
    seq: &'a [u8],
    masks: Vec<String>,
    seeds: Option<&'a SpacedSeeds>,
    k: u16,
    num_hashes: usize,
    start_pos: usize,
}

impl<'a> SeedNtHashBuilder<'a> {
    /// Starts building a new ntHash configuration from the given sequence.
    pub fn new(seq: &'a [u8]) -> Self {
        Self {
            seq,
            masks: Vec::new(),
            seeds: None,
            k: 0,
            num_hashes: 1,
            start_pos: 0,
        }
    }

    /// Sets the k-mer size.
    pub fn k(mut self, k: u16) -> Self {
        self.k = k;
        self
    }

    /// Adds seed masks where '1' indicates positions to hash.
    pub fn masks<S: Into<String>, I: IntoIterator<Item = S>>(mut self, m: I) -> Self {
        self.masks = m.into_iter().map(Into::into).collect();
        self
    }

    /// Uses precompiled seeds instead of [`masks`](Self::masks), so the lookup
    /// tables are shared rather than rebuilt for this sequence. Takes precedence
    /// over `masks`; `k` may be omitted, but if set it must equal
    /// [`seeds.k()`](SpacedSeeds::k).
    pub fn seeds(mut self, seeds: &'a SpacedSeeds) -> Self {
        self.seeds = Some(seeds);
        self
    }

    /// Specifies number of hashes per spaced seed.
    pub fn num_hashes(mut self, n: usize) -> Self {
        self.num_hashes = n;
        self
    }

    /// Sets the start position in the sequence.
    pub fn pos(mut self, p: usize) -> Self {
        self.start_pos = p;
        self
    }

    /// Finalizes the builder and returns an iterator over the hashes.
    pub fn finish(self) -> Result<SeedNtHashIter<'a>> {
        let hasher = match self.seeds {
            Some(seeds) => {
                if self.k != 0 && self.k != seeds.k() {
                    return Err(NtHashError::InvalidK);
                }
                SeedNtHash::with_seeds(self.seq, seeds, self.num_hashes, self.start_pos)?
            }
            None => SeedNtHash::new(
                self.seq,
                &self.masks,
                self.num_hashes,
                self.k,
                self.start_pos,
            )?,
        };
        Ok(SeedNtHashIter {
            hasher,
            done: false,
        })
    }
}

/// Iterator for traversing valid k-mers and yielding spaced-seed hashes.
pub struct SeedNtHashIter<'a> {
    hasher: SeedNtHash<'a>,
    done: bool,
}

impl<'a> SeedNtHashIter<'a> {
    /// Drive the hasher to completion, invoking `f(pos, &hashes)` for each
    /// valid k‑mer **without allocating**.
    ///
    /// The [`Iterator`] impl yields an owned `Vec<u64>` per k‑mer (one heap
    /// allocation each); this method lends the internal buffer to `f` instead,
    /// so the traversal allocates nothing. Windows with an ambiguous base at a
    /// care position are skipped, mirroring the [`Iterator`].
    ///
    /// On supported CPUs, SIMD processes independent windows in blocks of
    /// 64. The scalar roll handles tails and masks with few run boundaries.
    #[inline]
    pub fn for_each_hash<F: FnMut(usize, &[u64])>(mut self, mut f: F) {
        #[cfg(any(
            target_arch = "x86_64",
            all(target_arch = "aarch64", target_endian = "little")
        ))]
        if self.hasher.bulk(&mut f) {
            return;
        }
        while self.hasher.roll() {
            f(self.hasher.pos(), self.hasher.hashes());
        }
    }
}

impl<'a> Iterator for SeedNtHashIter<'a> {
    type Item = (usize, Vec<u64>);

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        if !self.hasher.roll() {
            self.done = true;
            return None;
        }
        Some((self.hasher.pos(), self.hasher.hashes().to_vec()))
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Basic Unit Test
// ─────────────────────────────────────────────────────────────────────────────
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn byte_codes_select_the_original_seed() {
        let seeds = [SEED_A, SEED_C, SEED_G, SEED_T, crate::constants::SEED_N];
        for (byte, seed) in SEED_TAB.into_iter().enumerate() {
            assert_eq!(seeds[code(byte) as usize], seed, "byte={byte}");
        }
    }

    #[test]
    fn compact_sites_match_byte_tables_over_one_period() {
        for d in 0..SROL_PERIOD {
            let rev = SROL_PERIOD - 1 - d;
            let site = Site::new(0, d, rev);
            for byte in u8::MIN..=u8::MAX {
                assert_eq!(
                    site.contribution(byte),
                    (
                        srol_table(byte, d),
                        srol_table(byte & CP_OFF, rev),
                        usize::from(SEED_TAB[byte as usize] == crate::constants::SEED_N),
                    ),
                    "byte={byte}, rotation={d}"
                );
            }
        }
    }

    #[test]
    fn basic_spaced_seed() {
        let seq = b"ATCGTACGATGCATGCATGCTGACG";
        let mut h = SeedNtHash::new(seq, &["000111", "010101"], 2, 6, 0).unwrap();
        assert!(h.roll()); // first valid
        let first = h.hashes()[0];
        assert!(h.roll()); // next valid
        assert_ne!(first, h.hashes()[0]); // hashes should differ
    }

    /// A mid-sequence `N` at a care position must be **skipped**, not treated as
    /// end-of-sequence. This mirrors the contiguous `NtHash`, which resumes
    /// after the ambiguous window.
    #[test]
    fn skips_ambiguous_windows_and_resumes() {
        // 'N' at index 8; valid 4-mers exist both before and after it.
        let seq = b"ACGTACGTNACGTACGTACGT";
        let k = 4u16;

        // Reference set of valid start positions = what the contiguous hasher emits.
        let expected: Vec<usize> = crate::NtHashBuilder::new(seq)
            .k(k)
            .finish()
            .unwrap()
            .map(|(p, _)| p)
            .collect();

        // All-care mask ("1111") makes each spaced window equal the contiguous one.
        let got: Vec<usize> = SeedNtHashBuilder::new(seq)
            .k(k)
            .masks(vec!["1111".to_string()])
            .finish()
            .unwrap()
            .map(|(p, _)| p)
            .collect();

        assert_eq!(
            got, expected,
            "SeedNtHash must skip N-windows and resume, like NtHash"
        );
    }
}
