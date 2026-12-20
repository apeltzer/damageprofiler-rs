//! `profile --emit mapdamage-2.2.3` against the recorded runs of mapDamage
//! 2.2.3.
//!
//! Every case under `tests/golden/mapdamage` is run with the options of
//! `profile` that do what the case's options of mapDamage do, in a directory
//! that holds its inputs under the names mapDamage saw. The four tables have
//! to be the same, but for the first line of the two that begin with comments,
//! which names the program, and the order of the rows of `lgdistribution.txt`,
//! which mapDamage writes in the order it first saw the lengths. `dnacomp.txt`
//! follows with M4-03. The cases of [`DIFFERENT`] show registered deviations
//! (`docs/deviations.md`): there the tables it names differ, and only those.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use assert_cmd::Command;

fn repository() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

/// The quoted strings of the `key = [...]` line of a `case.toml`.
fn list(text: &str, key: &str) -> Vec<String> {
    let start = format!("{key} = [");
    text.lines()
        .find(|line| line.starts_with(&start))
        .map(|line| {
            line.split('"')
                .skip(1)
                .step_by(2)
                .map(str::to_owned)
                .collect()
        })
        .unwrap_or_default()
}

/// The tables this tool writes, of those mapDamage writes.
const TABLES: [&str; 4] = [
    "misincorporation.txt",
    "lgdistribution.txt",
    "5pCtoT_freq.txt",
    "3pGtoA_freq.txt",
];

/// Cases that show a deviation: its identifier and the tables that differ.
/// Where mapDamage failed, it wrote no table, and this tool writes all four.
const DIFFERENT: [(&str, &str, &[&str]); 3] = [
    (
        "skipped-regions",
        "D-23",
        &["misincorporation.txt", "5pCtoT_freq.txt", "3pGtoA_freq.txt"],
    ),
    (
        "qualities-q20-unscored",
        "D-24",
        &["misincorporation.txt", "lgdistribution.txt"],
    ),
    ("past-the-end", "D-25", &[]),
];

/// The arguments of `profile` for those of mapDamage in a case.
fn translated(args: &[String]) -> Vec<String> {
    let mut ours = vec![
        "profile".to_owned(),
        "--emit".to_owned(),
        "mapdamage-2.2.3".to_owned(),
    ];
    let mut args = args.iter();
    while let Some(arg) = args.next() {
        let mut value = || args.next().expect("a value").clone();
        match arg.as_str() {
            "-i" | "-r" => ours.extend([arg.clone(), value()]),
            "-Q" => ours.extend(["--min-baseq".to_owned(), value()]),
            "-d" => ours.extend(["-o".to_owned(), value()]),
            // The Bayesian step is not part of the tables.
            "--no-stats" => {}
            other => panic!("no translation of mapDamage's {other}"),
        }
    }
    ours
}

/// A table as it is compared: without its first line, and the rows of the
/// lengths in order.
fn comparable(name: &str, text: &str) -> String {
    let mut lines: Vec<&str> = text.split_inclusive('\n').collect();
    if lines
        .first()
        .is_some_and(|line| line.starts_with("# table produced by "))
    {
        lines.remove(0);
    }
    if name == "lgdistribution.txt" {
        let header = lines
            .iter()
            .position(|line| line.starts_with("Std\t"))
            .expect("a line of column names");
        lines[header + 1..].sort_by_key(|line| {
            let mut fields = line.split('\t');
            let strand = fields.next().expect("strand").to_owned();
            let length: u64 = fields
                .next()
                .and_then(|length| length.parse().ok())
                .expect("a length");
            (strand, length)
        });
    }
    lines.concat()
}

/// The cases, each with the tables mapDamage wrote, and the files it wrote
/// that this tool does not.
fn cases() -> Vec<(String, BTreeMap<String, String>, Vec<String>)> {
    let golden = repository().join("tests/golden/mapdamage");
    let mut names: Vec<String> = fs::read_dir(&golden)
        .expect("the recordings")
        .map(|entry| {
            entry
                .expect("an entry")
                .file_name()
                .to_string_lossy()
                .into_owned()
        })
        .collect();
    names.sort();
    names
        .into_iter()
        .map(|name| {
            let mut tables = BTreeMap::new();
            let mut others = Vec::new();
            for entry in fs::read_dir(golden.join(&name).join("expected")).expect("expected") {
                let path = entry.expect("an entry").path();
                let file = path
                    .file_name()
                    .expect("a name")
                    .to_string_lossy()
                    .into_owned();
                if TABLES.contains(&file.as_str()) {
                    tables.insert(file, fs::read_to_string(&path).expect("a table"));
                } else if !file.starts_with('_') {
                    // Not its console output.
                    others.push(file);
                }
            }
            others.sort();
            (name, tables, others)
        })
        .collect()
}

#[test]
fn the_tables_are_those_of_mapdamage() {
    let cases = cases();
    assert!(cases.len() >= 8, "{} cases", cases.len());
    for (case, expected, others) in cases {
        let different = DIFFERENT
            .iter()
            .find(|(name, _, _)| *name == case)
            .map(|(_, _, tables)| *tables);
        if expected.is_empty() {
            assert_eq!(different, Some(&[][..]), "{case}: mapDamage wrote no table");
            assert!(others.is_empty(), "{case}: {others:?}");
        } else {
            assert_eq!(
                expected.len(),
                TABLES.len(),
                "{case}: the recording lacks a table"
            );
            assert_eq!(
                others,
                ["dnacomp.txt"],
                "{case}: files of mapDamage not compared"
            );
        }

        let directory = repository().join("tests/golden/mapdamage").join(&case);
        let text = fs::read_to_string(directory.join("case.toml")).expect("case.toml");
        let work = Path::new(env!("CARGO_TARGET_TMPDIR"))
            .join("mapdamage")
            .join(&case);
        if work.exists() {
            fs::remove_dir_all(&work).expect("old working directory removed");
        }
        fs::create_dir_all(&work).expect("working directory");
        for input in list(&text, "inputs") {
            let source = directory.join(&input);
            fs::copy(&source, work.join(source.file_name().expect("file name")))
                .expect("input copied");
        }
        let args = list(&text, "args");
        let input = &args[args.iter().position(|arg| arg == "-i").expect("-i") + 1];
        let output = Command::cargo_bin("damageprofiler-rs")
            .expect("binary is built by cargo")
            .args(translated(&args))
            .args(["--no-plots", "--no-report"])
            .current_dir(&work)
            .output()
            .expect("the binary runs");
        assert!(
            output.status.success(),
            "{case}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        let stem = input
            .rsplit_once('.')
            .map_or(input.as_str(), |(stem, _)| stem);
        let tables = work
            .join("out/compat/mapdamage")
            .join(format!("results_{stem}"));
        for name in TABLES {
            let ours = fs::read_to_string(tables.join(name))
                .unwrap_or_else(|error| panic!("{case}: {name}: {error}"));
            if let Some(recorded) = expected.get(name) {
                if different.is_some_and(|tables| tables.contains(&name)) {
                    assert_ne!(
                        comparable(name, &ours),
                        comparable(name, recorded),
                        "{case}: {name} is stated to differ"
                    );
                } else {
                    assert_eq!(
                        comparable(name, &ours),
                        comparable(name, recorded),
                        "{case}: {name}"
                    );
                }
            }
            if !name.ends_with("_freq.txt") {
                assert!(
                    ours.starts_with("# table produced by damageprofiler-rs ")
                        && ours.lines().next().is_some_and(
                            |line| line.ends_with(" in the layout of mapDamage version 2.2.3")
                        ),
                    "{case}: {name}: {}",
                    ours.lines().next().unwrap_or_default()
                );
            }
        }
        let written: Vec<String> = fs::read_dir(&tables)
            .expect("the folder of the tables")
            .map(|entry| {
                entry
                    .expect("an entry")
                    .file_name()
                    .to_string_lossy()
                    .into_owned()
            })
            .collect();
        assert_eq!(written.len(), TABLES.len(), "{case}: {written:?}");
    }
}

#[test]
fn the_rows_of_the_lengths_are_written_in_order() {
    // mapDamage writes them in the order it first saw them; the content is
    // the same, which the test above compares.
    let recorded = fs::read_to_string(
        repository().join("tests/golden/mapdamage/basic/expected/lgdistribution.txt"),
    )
    .expect("a recording");
    let rows = |text: &str| -> Vec<(String, u64)> {
        text.lines()
            .skip_while(|line| !line.starts_with("Std\t"))
            .skip(1)
            .map(|line| {
                let fields: Vec<&str> = line.split('\t').collect();
                (fields[0].to_owned(), fields[1].parse().expect("a length"))
            })
            .collect()
    };
    let mut sorted = rows(&recorded);
    sorted.sort();
    assert_ne!(rows(&recorded), sorted, "the recording is in order already");

    let work = Path::new(env!("CARGO_TARGET_TMPDIR")).join("mapdamage-order");
    if work.exists() {
        fs::remove_dir_all(&work).expect("old working directory removed");
    }
    fs::create_dir_all(&work).expect("working directory");
    let fixtures = repository().join("tests/fixtures");
    Command::cargo_bin("damageprofiler-rs")
        .expect("binary is built by cargo")
        .args(["profile", "-i"])
        .arg(fixtures.join("basic.sam"))
        .arg("-r")
        .arg(fixtures.join("ref1.fa"))
        .arg("-o")
        .arg(&work)
        .args(["--emit", "mapdamage-2.2.3", "--no-plots", "--no-report"])
        .assert()
        .success();
    let ours = fs::read_to_string(work.join("compat/mapdamage/results_basic/lgdistribution.txt"))
        .expect("our lengths");
    assert_eq!(rows(&ours), sorted);
}
