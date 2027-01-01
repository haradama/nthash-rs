use std::hash::BuildHasher;
use std::hash::Hasher;

use ahash::RandomState;
use criterion::{black_box, criterion_group, criterion_main, BenchmarkId, Criterion, Throughput};
use fnv::FnvHasher;
use fxhash::FxHasher64;
use xxhash_rust::xxh3::xxh3_64;

use nthash::NtHashIterator;
use nthash_rs::SeedNtHashBuilder;
use nthash_rs::{kmer::NtHashBuilder, BlindNtHashBuilder};

/// Generate a DNA sequence of length `len` by cycling through "ACGT".
///
/// The sequence is deliberately **N‑free**: the ntHash variants handle
/// ambiguous bases differently (`NtHash` skips N‑windows, `BlindNtHash` assumes
/// none exist, `SeedNtHash` skips windows with an N on a care site), so only an
/// N‑free input yields an apples‑to‑apples throughput comparison in which every
/// hasher processes all `len − k + 1` windows. N‑handling correctness is
/// covered by the regression tests, not here.
fn generate_dna(len: usize) -> String {
    const PATTERN: &[u8] = b"ACGT";
    (0..len)
        .map(|i| PATTERN[i % PATTERN.len()] as char)
        .collect()
}

fn bench_nthash(c: &mut Criterion) {
    let seq = generate_dna(1_000_000);
    let k: u16 = 31;
    let m: u8 = 1;

    let mut group = c.benchmark_group("nthash_vs_others");
    group.throughput(Throughput::Bytes(seq.len() as u64));

    group.bench_with_input(BenchmarkId::new("NtHash", seq.len()), &seq, |b, seq| {
        b.iter(|| {
            // One canonical hash per k-mer via the allocation-free, buffer-free
            // fast path — the direct analogue of luizirber's canonical iterator.
            NtHashBuilder::new(seq.as_bytes())
                .k(k)
                .num_hashes(m)
                .pos(0)
                .finish()
                .unwrap()
                .for_each_canonical(|_pos, hash| {
                    black_box(hash);
                });
        })
    });

    group.finish();
}

/// Comparison against the `nthash` crate (luizirber/nthash): its canonical
/// rolling iterator over the same single sequence, one hash per k-mer — the
/// direct analogue of our `NtHash` with `num_hashes = 1`.
fn bench_nthash_luizirber(c: &mut Criterion) {
    let seq = generate_dna(1_000_000);
    let k: usize = 31;

    let mut group = c.benchmark_group("nthash_vs_others");
    group.throughput(Throughput::Bytes(seq.len() as u64));

    group.bench_with_input(
        BenchmarkId::new("nthash(luizirber)", seq.len()),
        &seq,
        |b, seq| {
            b.iter(|| {
                let iter = NtHashIterator::new(seq.as_bytes(), k).unwrap();
                for h in iter {
                    black_box(h);
                }
            })
        },
    );

    group.finish();
}

fn bench_blindnthash(c: &mut Criterion) {
    let seq = generate_dna(1_000_000);
    let k: u16 = 31;
    let m: u8 = 1;

    let mut group = c.benchmark_group("nthash_vs_others");
    group.throughput(Throughput::Bytes(seq.len() as u64));

    group.bench_with_input(
        BenchmarkId::new("BlindNtHash", seq.len()),
        &seq,
        |b, seq| {
            b.iter(|| {
                BlindNtHashBuilder::new(seq.as_bytes())
                    .k(k)
                    .num_hashes(m)
                    .pos(0)
                    .finish()
                    .unwrap()
                    .for_each_canonical(|_pos, hash| {
                        black_box(hash);
                    });
            })
        },
    );

    group.finish();
}

fn bench_seednthash(c: &mut Criterion) {
    let seq = generate_dna(1_000_000);
    let k: u16 = 31;
    let m: usize = 1;

    let mut group = c.benchmark_group("nthash_vs_others");
    group.throughput(Throughput::Bytes(seq.len() as u64));

    // All-ones mask: every position is a care site (contiguous k-mer), so the
    // spaced-seed path does real work comparable to the other variants. (An
    // all-zeros mask has no care sites and would hash nothing.)
    let mask = "1".repeat(k as usize);
    group.bench_with_input(BenchmarkId::new("SeedNtHash", seq.len()), &seq, |b, seq| {
        b.iter(|| {
            SeedNtHashBuilder::new(seq.as_bytes())
                .k(k)
                .masks(vec![mask.clone()])
                .num_hashes(m)
                .pos(0)
                .finish()
                .unwrap()
                .for_each_hash(|_pos, hashes| {
                    black_box(hashes);
                });
        })
    });

    group.finish();
}

fn bench_xxh3(c: &mut Criterion) {
    let seq = generate_dna(1_000_000);
    let k: usize = 31;

    let mut group = c.benchmark_group("nthash_vs_others");
    group.throughput(Throughput::Bytes(seq.len() as u64));

    group.bench_with_input(BenchmarkId::new("xxh3_64", seq.len()), &seq, |b, seq| {
        b.iter(|| {
            let bytes = seq.as_bytes();
            // slide a k‑mer window and hash each one with xxh3_64
            for i in 0..=bytes.len().saturating_sub(k) {
                black_box(xxh3_64(&bytes[i..i + k]));
            }
        })
    });

    group.finish();
}

fn bench_ahash(c: &mut Criterion) {
    let seq = generate_dna(1_000_000);
    let k: usize = 31;

    let mut group = c.benchmark_group("nthash_vs_others");
    group.throughput(Throughput::Bytes(seq.len() as u64));

    group.bench_with_input(BenchmarkId::new("ahash", seq.len()), &seq, |b, seq| {
        let state = RandomState::new();
        b.iter(|| {
            let bytes = seq.as_bytes();
            for i in 0..=bytes.len().saturating_sub(k) {
                let mut hasher = state.build_hasher();
                hasher.write(&bytes[i..i + k]);
                black_box(hasher.finish());
            }
        })
    });

    group.finish();
}

fn bench_fnv(c: &mut Criterion) {
    let seq = generate_dna(1_000_000);
    let k: usize = 31;

    let mut group = c.benchmark_group("nthash_vs_others");
    group.throughput(Throughput::Bytes(seq.len() as u64));

    group.bench_with_input(BenchmarkId::new("fnv64", seq.len()), &seq, |b, seq| {
        b.iter(|| {
            let bytes = seq.as_bytes();
            for i in 0..=bytes.len().saturating_sub(k) {
                let mut hasher = FnvHasher::default();
                hasher.write(&bytes[i..i + k]);
                black_box(hasher.finish());
            }
        })
    });

    group.finish();
}

fn bench_fxhash(c: &mut Criterion) {
    let seq = generate_dna(1_000_000);
    let k: usize = 31;

    let mut group = c.benchmark_group("nthash_vs_others");
    group.throughput(Throughput::Bytes(seq.len() as u64));

    group.bench_with_input(BenchmarkId::new("fxhash64", seq.len()), &seq, |b, seq| {
        b.iter(|| {
            let bytes = seq.as_bytes();
            for i in 0..=bytes.len().saturating_sub(k) {
                let mut hasher = FxHasher64::default();
                hasher.write(&bytes[i..i + k]);
                black_box(hasher.finish());
            }
        })
    });

    group.finish();
}

// Include construction costs that are amortized away on long sequences.
fn bench_blind_short_read(c: &mut Criterion) {
    let seq = generate_dna(150);
    c.bench_function("BlindNtHash/150", |b| {
        b.iter(|| {
            BlindNtHashBuilder::new(black_box(seq.as_bytes()))
                .k(black_box(31))
                .num_hashes(1)
                .finish()
                .unwrap()
                .for_each_canonical(|_, hash| {
                    black_box(hash);
                });
        })
    });
}

fn bench_seed_masks(c: &mut Criterion) {
    let seq = generate_dna(100_000);
    let sparse = "10".repeat(15) + "1";
    let dense = "111110".repeat(5) + "1";
    c.bench_function("SeedNtHash/sparse_setup", |b| {
        b.iter(|| nthash_rs::SpacedSeeds::from_masks(black_box(&[&sparse]), 31).unwrap())
    });
    let sparse_seeds = nthash_rs::SpacedSeeds::from_masks(&[&sparse], 31).unwrap();
    c.bench_function("SeedNtHash/sparse_scan", |b| {
        b.iter(|| {
            SeedNtHashBuilder::new(seq.as_bytes())
                .seeds(&sparse_seeds)
                .num_hashes(1)
                .finish()
                .unwrap()
                .for_each_hash(|_, hashes| {
                    black_box(hashes);
                });
        })
    });
    let seeds = nthash_rs::SpacedSeeds::from_masks(&[sparse, dense], 31).unwrap();
    c.bench_function("SeedNtHash/mixed_scan", |b| {
        b.iter(|| {
            SeedNtHashBuilder::new(seq.as_bytes())
                .seeds(&seeds)
                .num_hashes(1)
                .finish()
                .unwrap()
                .for_each_hash(|_, hashes| {
                    black_box(hashes);
                });
        })
    });
}

// Exercise both the long-run SIMD path and the fallback for frequent gaps.
fn bench_contiguous_runs(c: &mut Criterion) {
    let mut group = c.benchmark_group("NtHash_runs");
    let mut x = 123u32;
    let clean: Vec<u8> = (0..1_000_000)
        .map(|_| {
            x = x.wrapping_mul(1664525).wrapping_add(1013904223);
            b"ACGT"[(x >> 30) as usize]
        })
        .collect();
    group.throughput(Throughput::Bytes(clean.len() as u64));
    for (name, gap) in [("clean", 0), ("N_every_10000", 10000), ("N_every_100", 100)] {
        let mut seq = clean.clone();
        if gap != 0 {
            for b in seq.iter_mut().step_by(gap) {
                *b = b'N';
            }
        }
        group.bench_function(name, |b| {
            b.iter(|| {
                NtHashBuilder::new(black_box(&seq))
                    .k(31)
                    .finish()
                    .unwrap()
                    .for_each_canonical(|_, hash| {
                        black_box(hash);
                    });
            });
        });
    }
    group.finish();
}

fn bench_batch(c: &mut Criterion) {
    let mut group = c.benchmark_group("ReadHasher");
    let hasher = nthash_rs::ReadHasher::new(31).unwrap();
    let mut x = 123u32;
    for len in [75, 150, 300, 543, 544, 1000, 10000] {
        let batch_size = if len > 512 { 64 } else { 512 };
        let reads: Vec<Vec<u8>> = (0..batch_size)
            .map(|_| {
                (0..len)
                    .map(|_| {
                        x = x.wrapping_mul(1664525).wrapping_add(1013904223);
                        b"ACGT"[(x >> 30) as usize]
                    })
                    .collect()
            })
            .collect();
        group.throughput(Throughput::Bytes((reads.len() * len) as u64));
        group.bench_function(len.to_string(), |b| {
            b.iter(|| {
                hasher
                    .hash_reads(black_box(&reads), |_, _, hash| {
                        black_box(hash);
                    })
                    .unwrap()
            })
        });
    }
    group.finish();
}

fn bench_minimizers(c: &mut Criterion) {
    let mut group = c.benchmark_group("Minimizers");
    let mut x = 123u32;
    let seq: Vec<_> = (0..500_000)
        .map(|_| {
            x = x.wrapping_mul(1664525).wrapping_add(1013904223);
            b"ACGT"[(x >> 30) as usize]
        })
        .collect();
    group.throughput(Throughput::Bytes(seq.len() as u64));
    for w in [1, 5, 10, 31, 100] {
        let scan = || {
            nthash_rs::MinimizerBuilder::new(black_box(&seq))
                .k(31)
                .w(w)
                .finish()
                .unwrap()
        };
        group.bench_function(BenchmarkId::new("iterator", w), |b| {
            b.iter(|| {
                for m in scan() {
                    black_box(m);
                }
            })
        });
        group.bench_function(BenchmarkId::new("for_each", w), |b| {
            b.iter(|| {
                scan().for_each(|m| {
                    black_box(m);
                });
            })
        });
    }
    group.finish();
}

fn bench_blind_stream(c: &mut Criterion) {
    let seq = generate_dna(1_000_000);
    let mut group = c.benchmark_group("BlindNtHash_stream");
    let input = &seq.as_bytes()[31..];
    group.throughput(Throughput::Bytes(input.len() as u64));
    let new = || nthash_rs::BlindNtHash::new(seq.as_bytes(), 31, 1, 0).unwrap();
    group.bench_function("roll", |b| {
        b.iter(|| {
            let mut h = new();
            for &byte in black_box(input) {
                h.roll(byte);
                black_box(h.hashes());
            }
        })
    });
    for size in [4096, 65536] {
        group.bench_function(BenchmarkId::new("roll_many", size), |b| {
            b.iter(|| {
                let mut h = new();
                for chunk in black_box(input).chunks(size) {
                    h.roll_many(chunk, |_, hashes| {
                        black_box(hashes);
                    });
                }
            })
        });
    }
    group.finish();
}

criterion_group!(
    benches,
    bench_nthash,
    bench_nthash_luizirber,
    bench_blindnthash,
    bench_blind_short_read,
    bench_blind_stream,
    bench_seednthash,
    bench_seed_masks,
    bench_batch,
    bench_minimizers,
    bench_contiguous_runs,
    bench_xxh3,
    bench_fnv,
    bench_fxhash,
    bench_ahash
);
criterion_main!(benches);
