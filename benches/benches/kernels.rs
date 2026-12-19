//! The inner loops of a run, each on its own.
//!
//! ```sh
//! cargo bench -p damageprofiler-benches
//! cargo bench -p damageprofiler-benches -- walk
//! ```
//!
//! What a whole run costs is measured on real files, with `hyperfine`
//! (`docs/decisions/0007-speed.md`). These are for the question that comes
//! after a change to one of the loops: whether that loop got slower. The
//! reads are made up, the same on every run, and resemble mapped reads in
//! what matters to a loop: their length, their operations, how often a base
//! differs.

use std::hint::black_box;
use std::path::Path;

use criterion::{Criterion, Throughput, criterion_group, criterion_main};
use damageprofiler_core::md::{htsjdk_md, reference_from_md};
use damageprofiler_core::record::{Flags, Record, parse_cigar};
use damageprofiler_core::source::{AlignmentFile, BatchSize, RawBatch, RawRecords, RecordSource};
use damageprofiler_core::statistics::dp11_statistics;
use damageprofiler_core::tally::Tally;
use damageprofiler_core::view::{AlignedReference, AlignmentView, Dp11View, NativeView};

/// A small generator of numbers, the same on every run.
struct Numbers(u64);

impl Numbers {
    fn below(&mut self, n: u64) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0 % n
    }

    fn base(&mut self) -> u8 {
        b"ACGT"[self.below(4) as usize]
    }
}

/// A read with the reference bases under it.
struct Aligned {
    record: Record,
    reference: Vec<u8>,
}

/// `count` reads of `length` bases, every fiftieth base different from the
/// reference, half of them on the reverse strand. With `indels`, a read has
/// two bases inserted and three deleted.
fn reads(count: usize, length: usize, indels: bool) -> Vec<Aligned> {
    let mut numbers = Numbers(0x9e37_79b9_7f4a_7c15);
    (0..count)
        .map(|_| {
            let cigar = if indels {
                let rest = length - 22;
                format!("20M2I{}M3D{}M", rest / 2, rest - rest / 2)
            } else {
                format!("{length}M")
            };
            let cigar = parse_cigar(cigar.as_bytes()).expect("a CIGAR");
            let under = if indels { length + 1 } else { length };
            let reference: Vec<u8> = (0..under).map(|_| numbers.base()).collect();
            // Where the read has no insertion or deletion it is the
            // reference; the few bases that this puts out of step with
            // indels are differences like any other.
            let mut sequence: Vec<u8> = (0..length).map(|i| reference[i]).collect();
            for base in &mut sequence {
                if numbers.below(50) == 0 {
                    *base = numbers.base();
                }
            }
            let record = Record {
                flags: Flags(if numbers.below(2) == 0 {
                    0
                } else {
                    Flags::REVERSE
                }),
                reference_id: Some(0),
                position: Some(0),
                cigar,
                qualities: vec![30; length],
                sequence,
                ..Record::default()
            };
            Aligned { record, reference }
        })
        .collect()
}

/// Walking an alignment and counting its columns, as `profile` and `legacy`
/// do for every read.
fn walk(c: &mut Criterion) {
    let mut group = c.benchmark_group("walk");
    let sets = [
        ("50 bases", reads(2000, 50, false)),
        ("100 bases", reads(1000, 100, false)),
        ("100 bases with indels", reads(1000, 100, true)),
        ("5000 bases", reads(20, 5000, false)),
    ];
    for (name, set) in &sets {
        let bases: usize = set.iter().map(|read| read.record.sequence.len()).sum();
        group.throughput(Throughput::Elements(bases as u64));
        group.bench_function(format!("profile, {name}"), |b| {
            let mut tally = Tally::native(25);
            b.iter(|| {
                for read in set {
                    let reference = AlignedReference::new(&read.reference);
                    NativeView
                        .walk(&read.record, &reference, &mut tally)
                        .expect("a read that fits its reference");
                }
                black_box(&mut tally);
            });
        });
        // The Java tool does not see deletions: its pseudo-reference is as
        // long as the read.
        if !name.contains("indels") {
            group.bench_function(format!("legacy, {name}"), |b| {
                let mut tally = Tally::dp11();
                b.iter(|| {
                    for read in set {
                        let reference = AlignedReference::new(&read.reference);
                        Dp11View
                            .walk(&read.record, &reference, &mut tally)
                            .expect("a read that fits its reference");
                    }
                    black_box(&mut tally);
                });
            });
        }
    }
    group.finish();
}

/// Finding the reference bases of a read from its `MD` tag, and writing the
/// tag that htsjdk would write.
fn md(c: &mut Criterion) {
    let mut group = c.benchmark_group("md");
    let set = reads(1000, 100, false);
    let mut tags = Vec::new();
    for read in &set {
        let mut tag = Vec::new();
        htsjdk_md(
            &read.record.cigar,
            &read.record.sequence,
            0,
            &read.reference,
            &mut tag,
        );
        tags.push(tag);
    }
    group.throughput(Throughput::Elements(set.len() as u64));
    group.bench_function("reference from MD, 100 bases", |b| {
        let mut bases = Vec::new();
        b.iter(|| {
            for (read, tag) in set.iter().zip(&tags) {
                reference_from_md(&read.record.cigar, &read.record.sequence, tag, &mut bases)
                    .expect("a tag that fits its read");
                black_box(&bases);
            }
        });
    });
    group.bench_function("MD from reference, 100 bases", |b| {
        let mut tag = Vec::new();
        b.iter(|| {
            for read in &set {
                htsjdk_md(
                    &read.record.cigar,
                    &read.record.sequence,
                    0,
                    &read.reference,
                    &mut tag,
                );
                black_box(&tag);
            }
        });
    });
    group.finish();
}

/// Decoding the records of a BAM file that are already unpacked: the 1,496
/// reads of `tests/fixtures/regions/reads.bam`.
fn decode(c: &mut Criterion) {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../tests/fixtures/regions/reads.bam");
    let mut file = AlignmentFile::open(&path).expect("the fixture");
    let mut batches = Vec::new();
    loop {
        let mut raw = RawBatch::default();
        let more = file
            .read_raw(&mut raw, BatchSize::DEFAULT)
            .expect("records");
        if !raw.is_empty() {
            batches.push(raw);
        }
        if !more {
            break;
        }
    }
    let records: usize = batches.iter().map(RawRecords::len).sum();
    let mut group = c.benchmark_group("decode");
    group.throughput(Throughput::Elements(records as u64));
    group.bench_function("BAM records", |b| {
        let mut record = Record::default();
        b.iter(|| {
            for raw in &batches {
                for index in 0..raw.len() {
                    raw.decode(index, &mut record).expect("a record");
                    black_box(&record);
                }
            }
        });
    });
    group.finish();
}

/// The summary statistics of `legacy`, which are those of one addition for
/// every read: for a thousand million reads of 130 lengths.
fn statistics(c: &mut Criterion) {
    let mut numbers = Numbers(0x2545_f491_4f6c_dd1d);
    let runs: Vec<(u32, u64)> = (0..130)
        .map(|length| (30 + length, 7_000_000 + numbers.below(1_400_000)))
        .collect();
    let reads: u64 = runs.iter().map(|&(_, count)| count).sum();
    assert!((900_000_000..1_100_000_000).contains(&reads));
    let mut group = c.benchmark_group("statistics");
    group.bench_function("legacy summary, 10^9 reads", |b| {
        b.iter(|| black_box(dp11_statistics(black_box(&runs))));
    });
    group.finish();
}

criterion_group!(kernels, walk, md, decode, statistics);
criterion_main!(kernels);
