//! Summary statistics and hash-map order against what Java computed.
//!
//! `tests/golden/java11/length-statistics/expected/statistics.tsv` was written by
//! `tests/fixtures/java/LengthStatistics.java` inside the DamageProfiler container,
//! with the tool's jar on the class path: the loops of DamageProfiler 1.1 over its
//! hash maps of read lengths, and the commons-math classes it calls. Each line
//! belongs to the line with the same number in `tests/fixtures/java/lengths.txt`.

mod common;

use std::fs;

use damageprofiler_core::histogram::Histogram;
use damageprofiler_core::java_format::double_to_string;
use damageprofiler_core::java_hash::integer_key_order;
use damageprofiler_core::record::Strand;
use damageprofiler_core::statistics::{FirstSeen, dp11_statistics, dp11_summary};

/// One side of an input line: lengths with counts in the order of first appearance.
fn side(text: &str) -> Vec<(u32, u64)> {
    text.split_whitespace()
        .map(|item| {
            let (length, count) = item.split_once('x').expect("length x count");
            (
                length.parse().expect("length"),
                count.parse().expect("count"),
            )
        })
        .collect()
}

fn keys(text: &str) -> Vec<u32> {
    text.split(',')
        .filter(|key| !key.is_empty())
        .map(|key| key.parse().expect("key"))
        .collect()
}

struct Case {
    line: usize,
    /// Lengths and counts as first seen, forward then reverse.
    seen: [Vec<(u32, u64)>; 2],
    /// Java's iteration order of the two maps.
    java_order: [Vec<u32>; 2],
    /// Mean, standard deviation and median as Java printed them.
    java: [String; 3],
}

fn cases() -> Vec<Case> {
    let repository = common::repository();
    let read = |path: &str| {
        let path = repository.join(path);
        fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
    };
    let input = read("tests/fixtures/java/lengths.txt");
    let output = read("tests/golden/java11/length-statistics/expected/statistics.tsv");
    assert_eq!(
        input.lines().count(),
        output.lines().count(),
        "one output line per input line"
    );
    input
        .lines()
        .zip(output.lines())
        .enumerate()
        .map(|(index, (input, output))| {
            let (forward, reverse) = input.split_once('|').expect("forward|reverse");
            let fields: Vec<&str> = output.split('\t').collect();
            assert_eq!(fields.len(), 5, "line {}", index + 1);
            Case {
                line: index + 1,
                seen: [side(forward), side(reverse)],
                java_order: [keys(fields[0]), keys(fields[1])],
                java: [
                    fields[2].to_owned(),
                    fields[3].to_owned(),
                    fields[4].to_owned(),
                ],
            }
        })
        .collect()
}

#[test]
fn hash_map_order_is_javas() {
    let (mut known, mut unknown, mut unknown_but_equal) = (0, 0, 0);
    for case in cases() {
        for (seen, java) in case.seen.iter().zip(&case.java_order) {
            let (order, certain) = integer_key_order(seen.iter().map(|&(length, _)| length));
            if certain {
                known += 1;
                assert_eq!(&order, java, "line {}", case.line);
            } else {
                unknown += 1;
                unknown_but_equal += usize::from(&order == java);
            }
        }
    }
    eprintln!(
        "order certain for {known} maps; uncertain for {unknown}, {unknown_but_equal} of them equal"
    );
    assert!(known > 1000, "{known}");
    // The input has maps with a slot that Java turns into a tree; they must be recognised.
    assert!(unknown >= 20, "{unknown}");
    assert!(
        unknown_but_equal < unknown,
        "the uncertain cases no longer show a difference"
    );
}

#[test]
fn statistics_are_javas_given_javas_order() {
    for case in cases() {
        let runs: Vec<(u32, u64)> = case
            .seen
            .iter()
            .zip(&case.java_order)
            .flat_map(|(seen, order)| {
                order.iter().map(|key| {
                    *seen
                        .iter()
                        .find(|(length, _)| length == key)
                        .expect("a key that was put in")
                })
            })
            .collect();
        let (mean, std_dev, median) = dp11_statistics(&runs);
        let ours = [mean, std_dev, median].map(double_to_string);
        assert_eq!(
            ours, case.java,
            "line {}: mean, standard deviation, median",
            case.line
        );
    }
}

#[test]
fn statistics_are_javas_from_histograms_and_first_appearance() {
    let mut compared = 0;
    for case in cases() {
        let mut lengths = [Histogram::new(), Histogram::new()];
        let mut first_seen = FirstSeen::new();
        for (strand, seen) in [Strand::Forward, Strand::Reverse]
            .into_iter()
            .zip(&case.seen)
        {
            for &(length, count) in seen {
                first_seen.add(strand, length);
                lengths[strand as usize].add_n(length, count);
            }
        }
        let summary = dp11_summary(&lengths, &first_seen);
        assert_eq!(
            double_to_string(summary.median),
            case.java[2],
            "line {}: median",
            case.line
        );
        if summary.order_is_known {
            compared += 1;
            assert_eq!(
                [summary.mean, summary.std_dev].map(double_to_string),
                case.java[..2],
                "line {}: mean, standard deviation",
                case.line
            );
        }
    }
    assert!(compared > 450, "{compared}");
}

/// The order has to matter in the recorded cases, or the tests above would not notice
/// a wrong one.
#[test]
fn the_recorded_cases_include_some_where_the_order_changes_the_result() {
    let mut differ = 0;
    for case in cases() {
        let mut ascending: Vec<(u32, u64)> = case.seen.iter().flatten().copied().collect();
        ascending.sort_unstable();
        // Lengths of both strands in one ascending list: not the Java order.
        let (mean, std_dev, _) = dp11_statistics(&ascending);
        differ += usize::from([mean, std_dev].map(double_to_string) != case.java[..2]);
    }
    assert!(differ >= 50, "{differ}");
}
