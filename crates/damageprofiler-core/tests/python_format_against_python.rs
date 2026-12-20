//! Numbers against what Python printed.
//!
//! `tests/golden/python/number-formatting/expected/fractions.tsv` was written
//! by `tests/fixtures/python/pmdtools_numbers.py` with the Python of the
//! PMDtools 0.60 container (Python 3.9.7), from the counts in
//! `tests/fixtures/r/ratios.txt`. Each line has two counts as they were given
//! and their fraction as PMDtools writes it in the table of `--deamination`,
//! in that of `--platypus` and in the line of `--first`, and the standard
//! error of `--first`.

mod common;

use std::fs;

use damageprofiler_core::python_format::{repr, round};

#[test]
fn every_fraction_is_written_as_python_writes_it() {
    let path =
        common::repository().join("tests/golden/python/number-formatting/expected/fractions.tsv");
    let text = fs::read_to_string(path).expect("the recording is there");
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some("count\tof\tdeamination\tplatypus\tfirst\tstandard_error")
    );
    let mut compared = 0;
    let mut different = Vec::new();
    for line in lines {
        let fields: Vec<&str> = line.split('\t').collect();
        let [count, of, deamination, platypus, first, error] = fields[..] else {
            panic!("not six fields: {line}");
        };
        let count: u64 = count.parse().expect("a count");
        let of: u64 = of.parse().expect("a count");
        let (ours_deamination, ours_platypus, fraction) = if of > 0 {
            let fraction = count as f64 / of as f64;
            (round(fraction, 5), round(fraction, 4), fraction)
        } else {
            ("-".to_owned(), "-".to_owned(), f64::NAN)
        };
        let ours_error = if fraction > 1.0 {
            "-".to_owned()
        } else if fraction == 0.0 || of == 0 {
            repr(f64::NAN)
        } else {
            repr((fraction * (1.0 - fraction) / of as f64).sqrt())
        };
        let ours = [ours_deamination, ours_platypus, repr(fraction), ours_error];
        if ours != [deamination, platypus, first, error] {
            different.push(format!("{line}: ours {}", ours.join("\t")));
        }
        compared += 1;
    }
    assert_eq!(compared, 16_888);
    assert!(
        different.is_empty(),
        "{} of {compared} differ, among them:\n{}",
        different.len(),
        different[..different.len().min(20)].join("\n")
    );
}
