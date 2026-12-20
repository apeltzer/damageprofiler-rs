//! Numbers against what R printed.
//!
//! `tests/golden/r/number-formatting/expected/fractions.tsv` was written by
//! `tests/fixtures/r/write_table.R` with the R of the mapDamage 2.2.3
//! container (R 4.4.2), from the counts in `tests/fixtures/r/ratios.txt`.
//! Each line has two counts as they were given and their fraction as
//! `write.table` writes it, the way mapDamage writes its frequency files.
//!
//! A larger file of the same shape can be compared with
//!
//! ```text
//! R_FORMAT_SWEEP=/path/to/fractions.tsv \
//!     cargo test -p damageprofiler-core --test r_format_against_r -- --ignored
//! ```

mod common;

use std::fs;
use std::path::Path;

use damageprofiler_core::r_format::write_table;

/// The lines of a file of fractions that are not written as R wrote them,
/// and the number of lines compared.
fn differences(path: &Path) -> (Vec<String>, usize) {
    let text = fs::read_to_string(path).expect("the recording is there");
    let mut lines = text.lines();
    assert_eq!(lines.next(), Some("count\tof\tfraction"));
    let mut compared = 0;
    let mut different = Vec::new();
    for line in lines {
        let fields: Vec<&str> = line.split('\t').collect();
        let [count, of, written] = fields[..] else {
            panic!("not three fields: {line}");
        };
        let count: f64 = count.parse().expect("a count");
        let of: f64 = of.parse().expect("a count");
        // R makes 0 / 0 NaN, and mapDamage makes NaN 0.
        let fraction = if of == 0.0 { 0.0 } else { count / of };
        let ours = write_table(fraction);
        if ours != written {
            different.push(format!("{line}: ours {ours}"));
        }
        compared += 1;
    }
    (different, compared)
}

#[test]
fn every_fraction_is_written_as_r_writes_it() {
    let path = common::repository().join("tests/golden/r/number-formatting/expected/fractions.tsv");
    let (different, compared) = differences(&path);
    assert_eq!(compared, 16_888);
    assert!(
        different.is_empty(),
        "{} of {compared} differ, among them:\n{}",
        different.len(),
        different[..different.len().min(20)].join("\n")
    );
}

#[test]
#[ignore = "needs R_FORMAT_SWEEP, a file written by write_table.R"]
fn a_sweep_is_written_as_r_writes_it() {
    let path = std::env::var("R_FORMAT_SWEEP").expect("R_FORMAT_SWEEP names a file");
    let (different, compared) = differences(Path::new(&path));
    assert!(
        different.is_empty(),
        "{} of {compared} differ, among them:\n{}",
        different.len(),
        different[..different.len().min(20)].join("\n")
    );
    eprintln!("{compared} fractions written as R wrote them");
}
