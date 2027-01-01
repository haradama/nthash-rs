# nthash‑rs

[<img alt="github" src="https://img.shields.io/badge/github-haradama/nthash__rs-8da0cb?style=for-the-badge&labelColor=555555&logo=github" height="20">](https://github.com/haradama/nthash-rs)
[<img alt="crates.io" src="https://img.shields.io/crates/v/nthash-rs.svg?style=for-the-badge&color=fc8d62&logo=rust" height="20">](https://crates.io/crates/nthash-rs)
[<img alt="docs.rs" src="https://img.shields.io/badge/docs.rs-nthash__rs-66c2a5?style=for-the-badge&labelColor=555555&logo=docs.rs" height="20">](https://docs.rs/nthash-rs)
[<img alt="build status" src="https://img.shields.io/github/actions/workflow/status/haradama/nthash-rs/rust.yml?branch=master&style=for-the-badge" height="20">](https://github.com/haradama/nthash-rs/actions)

Pure‑Rust port of the [ntHash](https://github.com/bcgsc/ntHash) rolling‑hash suite for DNA sequences, bit‑compatible with the C++ reference.

Compatibility is checked, not assumed: the test suite compares `NtHash`, `BlindNtHash` and `SeedNtHash` against vectors generated from the C++ library, and CI regenerates those vectors from a pinned commit of the reference on every run. The few inputs on which the reference has no well-defined output (for example `k < 3`, or spaced seeds over a sequence containing `N`) are listed in [tests/README.md](tests/README.md).

| Type | Use it for |
|---|---|
| `NtHash` / `NtHashBuilder` | contiguous k‑mers; windows containing `N` (or any other non‑ACGTU byte) are skipped |
| `BlindNtHash` / `BlindNtHashBuilder` | streaming over pre‑cleaned input; the caller feeds the bases, one at a time or in chunks |
| `SeedNtHash` / `SeedNtHashBuilder` / `SpacedSeeds` | spaced seeds (one or more `0`/`1` masks) |
| `MinimizerBuilder` | canonical (w, k)-minimizers |
| `ReadHasher` | many N‑free reads with one reusable hasher |

Bases are case-insensitive, and RNA `U` hashes exactly like `T`.

## Installation

```shell
cargo add nthash-rs
```

## Quick Start

```rust
use nthash_rs::{NtHashBuilder, NtHashError};

fn main() -> Result<(), NtHashError> {
    let seq = b"ACGTCAGTNNNNACGTACGT";
    let k = 4u16;
    let m = 2u8; // number of hashes per k-mer

    // Iterate over all valid k-mers (windows containing `N` are skipped).
    let iter = NtHashBuilder::new(seq).k(k).num_hashes(m).finish()?;

    for (pos, hashes) in iter {
        let kmer = String::from_utf8_lossy(&seq[pos..pos + k as usize]);
        println!("{kmer} → {hashes:x?}");
    }

    Ok(())
}
```

That iterator yields an owned `Vec<u64>` per k‑mer, which costs one allocation
each. Prefer the allocation-free forms when the hashes are consumed on the spot:

```rust
use nthash_rs::NtHashBuilder;

# fn main() -> nthash_rs::Result<()> {
let seq = b"ACGTCAGTNNNNACGTACGT";

// One canonical hash per k-mer, as a regular iterator.
for (pos, hash) in NtHashBuilder::new(seq).k(4).finish()?.canonical() {
    println!("{pos}: {hash:#x}");
}

// The same as a callback — the tightest loop.
NtHashBuilder::new(seq).k(4).finish()?
    .for_each_canonical(|pos, hash| println!("{pos}: {hash:#x}"));

// All `num_hashes` values per k-mer, borrowed from the hasher's buffer.
NtHashBuilder::new(seq).k(4).num_hashes(2).finish()?
    .for_each_hash(|pos, hashes| println!("{pos}: {hashes:x?}"));
# Ok(()) }
```

On fresh iterators, `for_each_canonical`, `for_each_hash`, and
`canonical().fold(...)` can use AVX-512F, AVX2, or little-endian AArch64 NEON for long
runs of A/C/G/T/U. The bulk scan switches to scalar rolling for short
runs and resumes partially consumed iterators from their current state.
Individual `next()` and `roll()` calls stay scalar.

### Low‑Level API

If you prefer to manage the rolling yourself:

```rust
use nthash_rs::NtHash;

# fn main() -> nthash_rs::Result<()> {
let seq = b"ACGTCAGTNNNNACGTACGT";

let mut h = NtHash::new(seq, 4, 2, 0)?; // k = 4, 2 hashes per k-mer, start at 0
while h.roll() {
    println!("{}: canonical {:#x}, forward {:#x}", h.pos(), h.hashes()[0], h.forward_hash());
}
# Ok(()) }
```

### Streaming pre-cleaned reads

`BlindNtHash::roll_many` emits one result for each new byte, excluding the
initial window. You can alternate it with `roll`, `roll_back`, and `peek`.
Long clean chunks can use AVX-512F, AVX2, or little-endian AArch64 NEON.
For a complete slice, `for_each_canonical`, `for_each_hash` and
`canonical().fold(...)` use the same SIMD kernels. A chunk containing an
ambiguous byte stays on the scalar path and emits every window.

```rust
use nthash_rs::BlindNtHash;

# fn main() -> nthash_rs::Result<()> {
let seq = b"ACGTCAGTACGTACGT";
let mut h = BlindNtHash::new(seq, 4, 1, 0)?;
println!("0: {:#x}", h.hashes()[0]);
for chunk in seq[4..].chunks(4096) {
    h.roll_many(chunk, |pos, hashes| println!("{pos}: {:#x}", hashes[0]));
}
# Ok(()) }
```

### Spaced seeds

Use `SeedNtHashIter::for_each_hash` to scan without per-window allocations.
It can process 64-window blocks with AVX-512F, AVX2 or little-endian
AArch64 NEON for up to 32 masks and k up to 512. It selects scalar rolling
when there are few run boundaries relative to the number of care sites.
A single all-ones mask can reuse the contiguous scan on long sequences.

```rust
use nthash_rs::{SeedNtHash, SeedNtHashBuilder, SpacedSeeds};

# fn main() -> nthash_rs::Result<()> {
// One-off: masks are compiled for this sequence.
for (pos, hashes) in SeedNtHashBuilder::new(b"ATCGTACGATGCATGCATGCTGACG")
    .k(6)
    .masks(["110011", "101101"])
    .finish()?
{
    println!("{pos}: {hashes:x?}"); // one hash per mask
}

// Many sequences, same seeds: compile the lookup tables once and share them.
let seeds = SpacedSeeds::from_masks(&["110011", "101101"], 6)?;
for read in [&b"ACGTACGTAC"[..], &b"TTGACCATGA"[..]] {
    let mut h = SeedNtHash::with_seeds(read, &seeds, 1, 0)?;
    while h.roll() {
        println!("{}: {:x?}", h.pos(), h.hashes());
    }
}
# Ok(()) }
```

### Minimizers

Minimizers use one buffer of `w` entries and retain the leftmost minimum on
ties. A gap resets the window. Use `for_each` or `fold` to take advantage of
bulk canonical hashing on long runs. With `w = 1` the scan emits every valid
k-mer without allocating a window buffer.

```rust
use nthash_rs::MinimizerBuilder;

# fn main() -> nthash_rs::Result<()> {
for m in MinimizerBuilder::new(b"ACGTACGTTGCATGCA").k(5).w(4).finish()? {
    println!("minimizer at {}: {:#x}", m.pos, m.hash);
}
# Ok(()) }
```

### Batch hashing of reads

```rust
use nthash_rs::ReadHasher;

# fn main() -> nthash_rs::Result<()> {
// N-free reads of any length >= k; the per-k setup is paid once for the batch.
let reads = ["ACGTACGT", "TTGGCCAATT", "GATTAC", "CCGG"];
ReadHasher::new(4)?.hash_reads(&reads, |read_idx, pos, hash| {
    println!("read {read_idx} @ {pos}: {hash:#x}");
})?;
# Ok(()) }
```

`hash_reads` automatically selects AVX-512F (8 reads), AVX2 (4 reads), or
NEON on little-endian AArch64 (2 reads). The AVX-512F kernel uses VBMI for
the split rotations when the CPU supports it. For best throughput, batch reads
of the same length. Each full group uses SIMD when `32 <= read_len - k <= 512`.
For longer reads, the hasher can split even a single read into consecutive
ranges of k-mer starts and hash them in parallel. Short remainders and
unsupported CPUs use the scalar path. Callback order is identical across paths.

## License

This project is MIT‑licensed (see [LICENSE](LICENSE)).
