//! The legacy output files against the files DamageProfiler 1.1 wrote.
//!
//! Every case under `tests/golden/damageprofiler` in which the Java tool wrote its
//! tables is run here from its own `case.toml`: the input goes through reader,
//! resolver and `dp-1.1` view, and each of the ten files is compared byte for byte
//! with the stored one.

mod common;

use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};

use damageprofiler_core::legacy::{Compat, FILES, LegacyReport};
use damageprofiler_core::record::Record;
use damageprofiler_core::reference::{IndexedFasta, ReferenceProvider};
use damageprofiler_core::resolve::{ReferenceResolver, ResolveError};
use damageprofiler_core::source::{AlignmentFile, RecordSource};
use damageprofiler_core::statistics::FirstSeen;
use damageprofiler_core::tally::Tally;
use damageprofiler_core::view::{AlignmentView, Dp11View};

/// The arguments of a golden case: the strings of the `args` line of `case.toml`.
fn arguments(case: &Path) -> Vec<String> {
    let text = fs::read_to_string(case.join("case.toml")).expect("case.toml");
    let line = text
        .lines()
        .find(|line| line.starts_with("args = ["))
        .expect("an args line");
    line.split('"')
        .skip(1)
        .step_by(2)
        .map(str::to_owned)
        .collect()
}

/// The fixture behind an input that the case gives another name: the file of the
/// `[[renamed_inputs]]` entry of `case.toml` with this name.
fn fixture_of(case: &Path, input: &str) -> String {
    let text = fs::read_to_string(case.join("case.toml")).expect("case.toml");
    let value = |line: &str| line.split('"').nth(1).expect("a quoted value").to_owned();
    let mut file = None;
    for line in text.lines() {
        if line.starts_with("file = ") {
            file = Some(value(line));
        } else if line.starts_with("name = ") && value(line) == input {
            let file = file.expect("file before name");
            return file.rsplit('/').next().expect("a file name").to_owned();
        }
    }
    input.to_owned()
}

/// What the Java tool was asked to do, as far as the files depend on it.
struct Options {
    /// The input as named on the command line.
    input: String,
    /// The file under `tests/fixtures` that it is.
    fixture: String,
    fasta: Option<String>,
    threshold: u32,
    only_merged: bool,
}

/// The options of a case, or why it is not for this test.
fn options(case: &Path) -> Result<Options, &'static str> {
    let arguments = arguments(case);
    let mut options = Options {
        input: String::new(),
        fixture: String::new(),
        fasta: None,
        threshold: 25,
        only_merged: false,
    };
    let mut output = false;
    let mut rest = arguments.iter();
    while let Some(argument) = rest.next() {
        let mut value = || rest.next().expect("an option value").clone();
        match argument.as_str() {
            "-i" => options.input = value(),
            "-o" => {
                value();
                output = true;
            }
            "-r" => options.fasta = Some(value()),
            "-t" => options.threshold = value().parse().expect("a number"),
            "-only_merged" => options.only_merged = true,
            // No influence on the text files.
            "-sslib" => {}
            "-s" | "-sf" => return Err("one directory per species: the legacy command, M1-07"),
            "-l" => return Err("-l other than 100 makes the Java tool fail (D-04)"),
            _ => return Err("not a run that writes tables"),
        }
    }
    options.fixture = fixture_of(case, &options.input);
    if output {
        Ok(options)
    } else {
        Err("no output directory")
    }
}

/// The ten files for one input, as this crate writes them.
fn files(options: &Options) -> Vec<(&'static str, String)> {
    let fixtures = common::repository().join("tests/fixtures");
    let mut file = AlignmentFile::open(fixtures.join(&options.fixture)).expect("fixture opens");
    let header = file.header().clone();
    let fasta = options
        .fasta
        .as_ref()
        .map(|name| IndexedFasta::open(fixtures.join(name)).expect("FASTA"));
    let provider = fasta.as_ref().map(|f| f as &dyn ReferenceProvider);
    let mut resolver = ReferenceResolver::new(&header, provider);

    let mut sinks = (Tally::dp11(), FirstSeen::new());
    let mut used_reads = 0u64;
    let mut references = BTreeSet::new();
    let mut record = Record::default();
    while file.read_record(&mut record).expect("fixture record") {
        if record.flags.is_unmapped() || (options.only_merged && !record.name.starts_with(b"M_")) {
            continue;
        }
        used_reads += 1;
        references.insert(record.reference_id);
        match resolver.htsjdk(&record) {
            Ok((reference, _)) => {
                Dp11View
                    .walk(&record, &reference, &mut sinks)
                    .expect("fixture record");
            }
            // The Java tool skips the read and goes on.
            Err(ResolveError::Unusable { .. }) => {}
            Err(error) => panic!("{}: {record}: {error}", options.input),
        }
    }
    let reference = match references.into_iter().collect::<Vec<_>>()[..] {
        [id] => header
            .reference(id)
            .map(|r| String::from_utf8_lossy(&r.name).into_owned()),
        _ => None,
    };
    let (tally, first_seen) = sinks;
    let report = LegacyReport {
        tally: &tally,
        first_seen: &first_seen,
        used_reads,
        input: &options.input,
        reference: reference.as_deref().unwrap_or(""),
        threshold: options.threshold,
        version: "1.1",
        compat: Compat::Java,
    };
    FILES
        .map(|name| (name, report.file(name).expect("a listed file")))
        .to_vec()
}

fn cases() -> Vec<PathBuf> {
    let root = common::repository().join("tests/golden/damageprofiler");
    let mut cases: Vec<PathBuf> = fs::read_dir(&root)
        .expect("golden cases")
        .map(|entry| entry.expect("directory entry").path())
        .filter(|path| path.join("case.toml").is_file())
        .collect();
    cases.sort();
    cases
}

/// Cases in which some files are known to differ, with the files and the reason.
const DEVIATIONS: [(&str, &[&str], &str); 1] = [(
    "md-run-over-deletion-clipped",
    &["lgdistribution.txt", "dmgprof.json"],
    "D-17: the Java tool counts the length of one read twice",
)];

/// Files the Java tool did not write because it failed on the way. With every read
/// skipped, the summary statistics are not numbers, and Gson refuses to write them.
const NOT_WRITTEN: [(&str, &str); 2] = [
    ("all-reads-skipped", "dmgprof.json"),
    ("all-reads-skipped", "editDistance.txt"),
];

#[test]
fn every_file_of_every_case_is_the_java_tools() {
    let mut compared = Vec::new();
    let mut left_out = Vec::new();
    let mut differences = Vec::new();
    for case in cases() {
        let name = case
            .file_name()
            .expect("a name")
            .to_string_lossy()
            .into_owned();
        let expected = case.join("expected");
        let options = match options(&case) {
            Ok(options) if expected.join("misincorporation.txt").is_file() => options,
            Ok(_) => {
                left_out.push(format!("{name}: the Java tool wrote no tables"));
                continue;
            }
            Err(reason) => {
                left_out.push(format!("{name}: {reason}"));
                continue;
            }
        };
        let deviating: &[&str] = DEVIATIONS
            .iter()
            .find(|(case, _, _)| *case == name)
            .map_or(&[], |(_, files, _)| files);
        for (file, ours) in files(&options) {
            let Ok(java) = fs::read_to_string(expected.join(file)) else {
                // The Java tool stopped before it got to this file.
                assert!(
                    NOT_WRITTEN.contains(&(name.as_str(), file)),
                    "{name}: no {file}"
                );
                continue;
            };
            assert!(
                !NOT_WRITTEN.contains(&(name.as_str(), file)),
                "{name}/{file} exists"
            );
            let equal = ours == java;
            if deviating.contains(&file) {
                assert!(
                    !equal,
                    "{name}/{file} no longer differs: remove it from DEVIATIONS"
                );
            } else if !equal {
                let line = ours
                    .lines()
                    .zip(java.lines())
                    .position(|(ours, java)| ours != java)
                    .unwrap_or_else(|| ours.lines().count().min(java.lines().count()));
                differences.push(format!(
                    "{name}/{file} line {}:\n  java {:?}\n  here {:?}",
                    line + 1,
                    java.lines().nth(line).unwrap_or("<end>"),
                    ours.lines().nth(line).unwrap_or("<end>")
                ));
            }
        }
        compared.push(name);
    }
    eprintln!(
        "compared: {}\nleft out:\n  {}",
        compared.join(", "),
        left_out.join("\n  ")
    );
    assert!(differences.is_empty(), "{}", differences.join("\n"));
    assert!(
        compared.len() >= 16,
        "only {} cases compared",
        compared.len()
    );
}

/// The rows of `editDistance.txt` for the lists of `tests/fixtures/java/edit_distances.txt`,
/// against what the Java tool's own statements gave in the container
/// (`tests/golden/java11/edit-distance-order`).
#[test]
fn edit_distance_rows_are_in_javas_order() {
    let repository = common::repository();
    let input = fs::read_to_string(repository.join("tests/fixtures/java/edit_distances.txt"))
        .expect("edit_distances.txt");
    let output = fs::read_to_string(
        repository.join("tests/golden/java11/edit-distance-order/expected/rows.tsv"),
    )
    .expect("rows.tsv");
    assert_eq!(input.lines().count(), output.lines().count());

    let (mut certain, mut uncertain, mut moved) = (0, 0, 0);
    for (number, (input, java)) in input.lines().zip(output.lines()).enumerate() {
        let mut tally = Tally::dp11();
        for item in input.split_whitespace() {
            let (distance, count) = item.split_once('x').expect("distance x count");
            tally.edit_distances.add_n(
                distance.parse().expect("distance"),
                count.parse().expect("count"),
            );
        }
        let first_seen = FirstSeen::new();
        let report = LegacyReport {
            tally: &tally,
            first_seen: &first_seen,
            used_reads: tally.edit_distances.total(),
            input: "reads.sam",
            reference: "",
            threshold: 25,
            version: "1.1",
            compat: Compat::Java,
        };
        let (order, known) = report.edit_distance_order();
        // "3.0:0 1.0:0" as the lines of the table.
        let java: String = java
            .split_whitespace()
            .map(|row| row.replace(':', "\t") + "\n")
            .collect();
        let ours = report.edit_distance();
        let ours = ours.split_once("Occurrences\n").expect("the header").1;
        if known {
            certain += 1;
            assert_eq!(ours, java, "line {}", number + 1);
        } else {
            uncertain += 1;
            assert_eq!(order.len(), java.lines().count(), "line {}", number + 1);
            // Every row counts once when the order within a slot differs.
            moved += ours
                .lines()
                .zip(java.lines())
                .filter(|(ours, java)| ours != java)
                .count();
        }
    }
    eprintln!(
        "order certain for {certain} lists; uncertain for {uncertain}, {moved} rows elsewhere"
    );
    assert!(certain >= 300, "{certain}");
}

/// The order of the rows for as many reads as a Java list can hold, against
/// what the Java runtime gave (`tests/golden/java11/edit-distance-order-large`).
/// The table that decides the order has up to 2^30 slots there; none of them
/// may be allocated here. Some lists hold values far beyond any edit distance,
/// which show how many slots the table has.
#[test]
fn edit_distance_rows_of_very_large_inputs_are_in_javas_order() {
    let repository = common::repository();
    let input =
        fs::read_to_string(repository.join("tests/fixtures/java/edit_distance_order_large.txt"))
            .expect("edit_distance_order_large.txt");
    let output = fs::read_to_string(
        repository.join("tests/golden/java11/edit-distance-order-large/expected/rows.txt"),
    )
    .expect("rows.txt");
    assert_eq!(input.lines().count(), output.lines().count());

    let (mut certain, mut uncertain, mut moved, mut largest) = (0, 0, 0, 0);
    for (number, (input, java)) in input.lines().zip(output.lines()).enumerate() {
        let mut items = input.split_whitespace();
        let reads: u64 = items.next().expect("reads").parse().expect("a number");
        let distinct: Vec<u32> = items
            .map(|item| item.parse().expect("a distance"))
            .collect();
        assert!(reads >= distinct.len() as u64, "line {}", number + 1);
        assert!(distinct.is_sorted(), "line {}", number + 1);
        largest = largest.max(reads);

        let (order, known) =
            damageprofiler_core::legacy::edit_distance_order(reads, distinct.iter().copied());
        let java: Vec<u32> = java
            .split_whitespace()
            .map(|distance| distance.parse::<f64>().expect("a distance") as u32)
            .collect();
        assert_eq!(order.len(), java.len(), "line {}", number + 1);
        if known {
            certain += 1;
            assert_eq!(order, java, "line {}: {reads} reads", number + 1);
        } else {
            uncertain += 1;
            moved += order.iter().zip(&java).filter(|(a, b)| a != b).count();
        }
    }
    eprintln!(
        "order certain for {certain} lists; uncertain for {uncertain}, {moved} rows elsewhere"
    );
    assert_eq!(largest, i32::MAX as u64);
    assert!(certain >= 100, "{certain}");
}
