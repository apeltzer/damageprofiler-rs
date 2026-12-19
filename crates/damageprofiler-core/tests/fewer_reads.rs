//! A run that counts fewer reads than the input has (`--max-reads`,
//! `--subsample`) counts them as a run on a file with those reads alone.
//!
//! The test works out from the record lines which reads such a run is to
//! count, writes them into a file of their own and has that file counted
//! without any limit. The run on the whole file has to give exactly that:
//! the counters, the groups, the reads that were left out for a flag, the
//! reads that were skipped and their names.
//!
//! * For a number of reads, the file ends with the read that makes the
//!   number. Which reads count is read off the line: no flag that keeps a
//!   read out, and an `MD` tag that fits.
//! * For a share of the reads, the file has the records whose names the
//!   share keeps. Which names those are is asked of [`Subsample`]; that it
//!   answers by the rule it documents is tested where it is defined.
//!
//! Each run is repeated with other numbers of threads and other batch sizes,
//! and on the same records as BAM.

mod common;

use std::fs;
use std::num::NonZero;
use std::path::{Path, PathBuf};

use common::many_reads;
use damageprofiler_core::grouping::By;
use damageprofiler_core::pool::Threads;
use damageprofiler_core::profile::{self, Profile};
use damageprofiler_core::record::Strand;
use damageprofiler_core::sampling::{Sampling, Subsample};
use damageprofiler_core::source::{AlignmentFile, BatchSize};

const READS: usize = 6_000;

/// An `MD` tag that fits none of the reads: they are all longer.
const NO_FIT: &str = "MD:Z:7";

/// The made-up reads of the other tests. Now and then one has an `MD` tag
/// that does not fit, so it is skipped, and now and then one has the name of
/// the read before it, as the two reads of a pair have.
fn records() -> Vec<String> {
    let mut lines = many_reads::records(READS);
    for index in 0..lines.len() {
        if index % 97 == 5 {
            lines[index] = many_reads::with_field(&lines[index], 12, NO_FIT);
        }
        if index % 50 == 49 {
            let name = name_of(&lines[index - 1]).to_owned();
            lines[index] = many_reads::with_field(&lines[index], 0, &name);
        }
    }
    lines
}

fn name_of(line: &str) -> &str {
    line.split('\t').next().expect("a name")
}

/// Whether the read of a record line is counted.
fn counts(line: &str) -> bool {
    many_reads::counted_name(line).is_some() && !line.ends_with(NO_FIT)
}

/// A fresh directory for one test.
fn scratch(test: &str) -> PathBuf {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("fewer")
        .join(test);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old directory removed");
    }
    fs::create_dir_all(&directory).expect("directory");
    directory
}

/// The record lines as a SAM file and as a BAM file.
fn written(directory: &Path, name: &str, lines: &[String]) -> [PathBuf; 2] {
    let text = many_reads::sam(lines);
    let sam = directory.join(format!("{name}.sam"));
    fs::write(&sam, &text).expect("file written");
    let bam = directory.join(format!("{name}.bam"));
    common::write_bam(&bam, &text);
    [sam, bam]
}

fn counted(path: &Path, by: &By, sampling: &Sampling, threads: Threads) -> Profile {
    let mut file = AlignmentFile::open_with(path, threads.unpackers()).expect("a file");
    profile::count_sampled(&mut file, None, 25, by, sampling, threads)
        .expect("the reads are counted")
}

/// One thread and several, with the usual batches and with small ones.
fn ways() -> Vec<Threads> {
    let mut ways = vec![Threads::ONE, Threads::new(2), Threads::new(16)];
    for (total, records) in [(1, 1), (1, 7), (3, 5), (16, 1), (16, 64)] {
        ways.push(Threads::new(total).with_batch(BatchSize::of_records(records)));
    }
    ways
}

fn at_most(reads: u64) -> Sampling {
    Sampling {
        max_reads: Some(NonZero::new(reads).expect("not zero")),
        ..Sampling::ALL
    }
}

fn share(fraction: f64, seed: u64) -> Subsample {
    Subsample::new(fraction, seed).expect("a fraction")
}

/// How many of the first lines it takes for `reads` of those that `keep` to
/// be counted; all lines if there are not that many.
fn lines_up_to(lines: &[String], reads: u64, keep: impl Fn(&str) -> bool) -> usize {
    let mut counted = 0;
    for (index, line) in lines.iter().enumerate() {
        if keep(line) && counts(line) {
            counted += 1;
            if counted == reads {
                return index + 1;
            }
        }
    }
    lines.len()
}

#[test]
fn counting_stops_with_the_read_that_makes_the_number() {
    let directory = scratch("number");
    let lines = records();
    let whole = written(&directory, "whole", &lines);
    let all = lines.iter().filter(|line| counts(line)).count() as u64;
    // Reads are left out and skipped, or the test would show little.
    assert!(all + 300 < READS as u64 && all > 5_000, "{all}");
    let by_reference = By::parse("reference").expect("a key");

    for reads in [
        1,
        2,
        3,
        511,
        512,
        513,
        1_000,
        4_321,
        all - 1,
        all,
        all + 1,
        u64::MAX,
    ] {
        let end = lines_up_to(&lines, reads, |_| true);
        assert!(end < lines.len() || reads >= all, "{reads}");
        let [beginning, _] = written(&directory, &format!("first{reads}"), &lines[..end]);
        for by in [&By::NOTHING, &by_reference] {
            let expected = counted(&beginning, by, &Sampling::ALL, Threads::ONE);
            assert_eq!(expected.used(), reads.min(all), "{reads}");
            assert_eq!(expected.records, end as u64, "{reads}");
            for path in &whole {
                for threads in ways() {
                    let run = counted(path, by, &at_most(reads), threads);
                    assert_eq!(run, expected, "{reads} of {path:?}, {threads:?}");
                }
            }
        }
    }
}

#[test]
fn a_share_of_the_reads_is_counted_as_a_file_of_those_reads() {
    let directory = scratch("share");
    let lines = records();
    let whole = written(&directory, "whole", &lines);
    let by_reference = By::parse("reference").expect("a key");

    for (fraction, seed) in [(0.5, 0), (0.1, 7), (0.9, 1), (0.02, u64::MAX), (1.0, 3)] {
        let subsample = share(fraction, seed);
        let kept: Vec<String> = lines
            .iter()
            .filter(|line| subsample.keeps(name_of(line).as_bytes()))
            .cloned()
            .collect();
        if fraction < 1.0 {
            // Within five standard deviations of what the fraction promises.
            let expected = READS as f64 * fraction;
            let deviation = (expected * (1.0 - fraction)).sqrt();
            assert!(
                (kept.len() as f64 - expected).abs() < 5.0 * deviation,
                "{fraction}, seed {seed}: {} of {READS}",
                kept.len()
            );
        } else {
            assert_eq!(kept.len(), READS);
        }
        let [alone, _] = written(&directory, &format!("share{fraction}-{seed}"), &kept);
        let sampling = Sampling {
            subsample: Some(subsample),
            ..Sampling::ALL
        };
        for by in [&By::NOTHING, &by_reference] {
            let mut expected = counted(&alone, by, &Sampling::ALL, Threads::ONE);
            assert_eq!(expected.records, kept.len() as u64);
            // The run on the whole file has seen the other records as well.
            expected.records = READS as u64;
            expected.not_sampled = (READS - kept.len()) as u64;
            for path in &whole {
                for threads in ways() {
                    let run = counted(path, by, &sampling, threads);
                    assert_eq!(run, expected, "{fraction}, {seed}: {path:?}, {threads:?}");
                }
            }
        }
    }
}

/// Which reads are kept does not depend on where they are in the file.
#[test]
fn the_same_reads_are_kept_in_another_order() {
    let directory = scratch("order");
    let lines = records();
    let mut turned = lines.clone();
    turned.reverse();
    let [forward, _] = written(&directory, "forward", &lines);
    let [_, backward] = written(&directory, "backward", &turned);
    let sampling = Sampling {
        subsample: Some(share(0.25, 11)),
        ..Sampling::ALL
    };
    let by = By::parse("reference").expect("a key");
    let one = counted(&forward, &by, &sampling, Threads::ONE);
    let other = counted(&backward, &by, &sampling, Threads::new(4));
    assert!(one.used() > 1_000 && one.used() < 2_000, "{}", one.used());
    // All but the names of the first skipped reads, which are other reads.
    assert_eq!(one.tally, other.tally);
    assert_eq!(one.strata, other.strata);
    assert_eq!(one.not_sampled, other.not_sampled);
    assert_eq!(one.filtered, other.filtered);
    assert_eq!(one.skipped, other.skipped);
}

/// With one seed, a smaller share is part of a larger one: no base is
/// counted more often in the smaller.
#[test]
fn a_smaller_share_has_no_read_that_a_larger_one_lacks() {
    let directory = scratch("nested");
    let lines = records();
    let [whole, _] = written(&directory, "whole", &lines);
    let of = |fraction| {
        let sampling = Sampling {
            subsample: Some(share(fraction, 5)),
            ..Sampling::ALL
        };
        counted(&whole, &By::NOTHING, &sampling, Threads::ONE)
    };
    let (small, large, all) = (of(0.2), of(0.6), of(1.0));
    assert!(small.used() < large.used() && large.used() < all.used());
    for strand in [Strand::Forward, Strand::Reverse] {
        for (part, of) in [(&small, &large), (&large, &all)] {
            for (length, count) in part.tally.lengths(strand).iter() {
                assert!(count <= of.tally.lengths(strand).count(length), "{length}");
            }
        }
    }
}

#[test]
fn both_together_count_the_first_so_many_of_the_share() {
    let directory = scratch("both");
    let lines = records();
    let whole = written(&directory, "whole", &lines);
    let subsample = share(0.3, 2);
    let keeps = |line: &str| subsample.keeps(name_of(line).as_bytes());
    let all = lines
        .iter()
        .filter(|line| keeps(line) && counts(line))
        .count() as u64;
    assert!(all > 1_200, "{all}");

    for reads in [1, 2, 100, 1_000, all, all + 1] {
        let end = lines_up_to(&lines, reads, keeps);
        assert!(end < lines.len() || reads >= all, "{reads}");
        let kept: Vec<String> = lines[..end]
            .iter()
            .filter(|line| keeps(line))
            .cloned()
            .collect();
        let [alone, _] = written(&directory, &format!("both{reads}"), &kept);
        let mut expected = counted(&alone, &By::NOTHING, &Sampling::ALL, Threads::ONE);
        assert_eq!(expected.used(), reads.min(all), "{reads}");
        expected.records = end as u64;
        expected.not_sampled = (end - kept.len()) as u64;
        let sampling = Sampling {
            subsample: Some(subsample),
            ..at_most(reads)
        };
        for path in &whole {
            for threads in ways() {
                let run = counted(path, &By::NOTHING, &sampling, threads);
                assert_eq!(run, expected, "{reads} of {path:?}, {threads:?}");
            }
        }
    }
}
