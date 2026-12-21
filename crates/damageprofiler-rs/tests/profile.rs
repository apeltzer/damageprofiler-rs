//! The `profile` command.
//!
//! No original tool writes these files, so there is no output to be equal to.
//! The tests are of three kinds:
//!
//! * Where the native conventions and those of DamageProfiler 1.1 agree, which
//!   is for reads without clipped bases, insertions, deletions or filtered
//!   flags, the native tables must hold the numbers of the Java tool's recorded
//!   files.
//! * Where they differ, the expected numbers follow from how the fixture was
//!   built (`tests/fixtures/make_edge.py`), and the test says which deviation
//!   it shows.
//! * Errors and the read accounting of the summary file.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Output;

use assert_cmd::Command;
use serde_json::Value;

fn repository() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

fn fixture(name: &str) -> PathBuf {
    repository().join("tests/fixtures").join(name)
}

/// The output of one run.
struct Run {
    output: Output,
    directory: PathBuf,
}

impl Run {
    fn stderr(&self) -> String {
        String::from_utf8_lossy(&self.output.stderr).into_owned()
    }

    fn text(&self, name: &str) -> String {
        fs::read_to_string(self.directory.join(name)).unwrap_or_else(|error| {
            panic!("{name}: {error}\n{}", self.stderr());
        })
    }

    /// A table as rows of column name to value.
    fn table(&self, name: &str) -> Vec<BTreeMap<String, String>> {
        let text = self.text(name);
        let mut lines = text.lines();
        let header: Vec<&str> = lines.next().expect("a header line").split('\t').collect();
        lines
            .map(|line| {
                let fields: Vec<&str> = line.split('\t').collect();
                assert_eq!(fields.len(), header.len(), "{name}: {line}");
                header
                    .iter()
                    .zip(fields)
                    .map(|(key, value)| ((*key).to_owned(), value.to_owned()))
                    .collect()
            })
            .collect()
    }

    fn json(&self) -> Value {
        serde_json::from_str(&self.text("damageprofiler-rs.json")).expect("valid JSON")
    }

    /// Sum of the `count` column of `counts.tsv` over the rows that `keep`.
    fn count(&self, keep: impl Fn(&BTreeMap<String, String>) -> bool) -> u64 {
        self.table("counts.tsv")
            .iter()
            .filter(|row| keep(row))
            .map(|row| row["count"].parse::<u64>().expect("a count"))
            .sum()
    }
}

/// Runs `profile` on a fixture, with the output in a directory of its own.
fn profile(test: &str, input: &str, more: &[&str]) -> Run {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("profile")
        .join(test);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old output removed");
    }
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .arg("profile")
        .arg("-i")
        .arg(fixture(input))
        .arg("-o")
        .arg(&directory)
        .args(more)
        .output()
        .expect("the command runs");
    Run { output, directory }
}

fn with_reference(name: &str) -> Vec<String> {
    vec![
        "-r".to_owned(),
        fixture(name).to_string_lossy().into_owned(),
    ]
}

/// A file the Java tool wrote for a golden case, without its `#` lines.
fn java(case: &str, file: &str) -> Vec<Vec<String>> {
    let path = repository()
        .join("tests/golden/damageprofiler")
        .join(case)
        .join("expected")
        .join(file);
    fs::read_to_string(&path)
        .unwrap_or_else(|error| panic!("{}: {error}", path.display()))
        .lines()
        .filter(|line| !line.starts_with('#'))
        .skip(1)
        .map(|line| line.split('\t').map(str::to_owned).collect())
        .collect()
}

/// A count the Java tool printed as a double, such as `12.0`.
fn java_count(text: &str) -> u64 {
    let value: f64 = text
        .parse()
        .unwrap_or_else(|_| panic!("not a number: {text}"));
    assert!(value >= 0.0 && value.fract() == 0.0, "not a count: {text}");
    value as u64
}

/// Golden cases of reads without clips, indels or filtered flags, with the
/// input and the reference this tool is given.
const AGREEING: [(&str, &str, Option<&str>); 5] = [
    ("basic", "basic.sam", None),
    ("two-refs-default", "two_refs.sam", None),
    ("chrT-md", "basic_chrT.sam", None),
    (
        "chrT-no-md-with-reference",
        "basic_chrT_no_md.sam",
        Some("chrT.fa"),
    ),
    ("gi-name-md-and-reference", "gi.sam", Some("gi.fa")),
];

fn agreeing(test: &str, case: &str, input: &str, reference: Option<&str>) -> Run {
    let mut more = vec!["--window".to_owned(), "100".to_owned()];
    if let Some(reference) = reference {
        more.extend(with_reference(reference));
    }
    let more: Vec<&str> = more.iter().map(String::as_str).collect();
    // Tests run at the same time: each needs a directory of its own.
    let run = profile(&format!("agreeing-{test}-{case}"), input, &more);
    assert!(run.output.status.success(), "{case}: {}", run.stderr());
    run
}

/// The rows of one stratum in `counts.tsv` against a `misincorporation.txt`
/// of the Java tool: reference base counts and all twelve substitutions, for
/// 100 positions of both ends and strands.
fn assert_counts_are_the_java_tools(run: &Run, stratum: &str, rows: &[Vec<String>], case: &str) {
    const SUBSTITUTIONS: [&str; 12] = [
        "G>A", "C>T", "A>G", "T>C", "A>C", "A>T", "C>G", "C>A", "T>G", "T>A", "G>C", "G>T",
    ];
    // (end, strand, position, reference, read) -> count
    let mut ours: BTreeMap<(String, String, String, String, String), u64> = BTreeMap::new();
    for row in run.table("counts.tsv") {
        if row["stratum"] != stratum {
            continue;
        }
        let key = (
            row["end"].clone(),
            row["strand"].clone(),
            row["position"].clone(),
            row["reference"].clone(),
            row["read"].clone(),
        );
        *ours.entry(key).or_default() += row["count"].parse::<u64>().expect("a count");
    }
    assert!(!ours.is_empty(), "{case}: no rows of {stratum}");
    let pair = |row: &[String], reference: &str, read: &str| -> u64 {
        let key = (
            row[1].clone(),
            row[2].clone(),
            row[3].clone(),
            reference.to_owned(),
            read.to_owned(),
        );
        ours.get(&key).copied().unwrap_or(0)
    };

    assert_eq!(rows.len(), 400, "{case}");
    let mut compared = 0;
    for row in rows {
        let at = format!("{case} {} {} {}", row[1], row[2], row[3]);
        let mut total = 0;
        for (column, base) in ["A", "C", "G", "T"].into_iter().enumerate() {
            let reference_base: u64 = ["A", "C", "G", "T"]
                .into_iter()
                .map(|read| pair(row, base, read))
                .sum();
            assert_eq!(reference_base, java_count(&row[4 + column]), "{at} {base}");
            total += reference_base;
        }
        assert_eq!(total, java_count(&row[8]), "{at} Total");
        for (column, substitution) in SUBSTITUTIONS.into_iter().enumerate() {
            let (reference, read) = substitution.split_once('>').expect("X>Y");
            // D-02: in three blocks the Java tool leaves out the tab after
            // the last substitution, so its count runs into the next field.
            let field = &row[9 + column];
            let field = match field.find('.') {
                Some(dot) => &field[..dot + 2],
                None => field,
            };
            assert_eq!(
                pair(row, reference, read),
                java_count(field),
                "{at} {substitution}"
            );
            compared += 1;
        }
    }
    assert_eq!(compared, 4800, "{case}");
}

/// The rows of one stratum in `lengths.tsv` as the Java tool's
/// `lgdistribution.txt` has them, sorted.
fn lengths_of(run: &Run, stratum: &str) -> Vec<Vec<String>> {
    let mut rows: Vec<Vec<String>> = run
        .table("lengths.tsv")
        .iter()
        .filter(|row| row["stratum"] == stratum)
        .map(|row| {
            vec![
                row["strand"].clone(),
                row["length"].clone(),
                row["count"].clone(),
            ]
        })
        .collect();
    rows.sort();
    rows
}

/// `counts.tsv` against the Java tool's `misincorporation.txt`.
#[test]
fn counts_are_the_java_tools_where_the_conventions_agree() {
    for (case, input, reference) in AGREEING {
        let run = agreeing("counts", case, input, reference);
        let rows = java(case, "misincorporation.txt");
        assert_counts_are_the_java_tools(&run, "all", &rows, case);
        // The fixtures have no insertions or deletions, and neither do the counts.
        assert_eq!(
            run.count(|row| row["reference"] == "-" || row["read"] == "-"),
            0,
            "{case}"
        );
    }
}

/// Golden cases in which the Java tool was given reference names (`-s`,
/// `-sf`) and wrote a folder per name, with the input and the names.
const PER_NAME: [(&str, &str, &[&str]); 2] = [
    (
        "species-file",
        "two_refs.sam",
        &["ref1", "gi|15826865|ref|NC_002677.1|"],
    ),
    ("species-list", "prefix_refs.sam", &["ref1", "ref10"]),
];

/// `--by reference` gives in one run what the Java tool gives for one name
/// after the other: the rows of a reference sequence against the files in the
/// folder of that name.
#[test]
fn groups_by_reference_are_the_java_tools_runs_per_name() {
    for (case, input, names) in PER_NAME {
        let run = profile(
            &format!("per-name-{case}"),
            input,
            &["--window", "100", "--by", "reference"],
        );
        assert!(run.output.status.success(), "{case}: {}", run.stderr());
        let strata: Vec<String> = run
            .table("strata.tsv")
            .iter()
            .map(|row| row["stratum"].clone())
            .collect();
        let mut expected = vec!["all"];
        expected.extend(names);
        // Both inputs have their reads in the order of the header.
        assert_eq!(strata, expected, "{case}");

        let mut reads = 0;
        for name in names {
            let at = format!("{case} {name}");
            let rows = java(case, &format!("{name}/misincorporation.txt"));
            assert_counts_are_the_java_tools(&run, name, &rows, &at);
            let mut theirs = java(case, &format!("{name}/lgdistribution.txt"));
            theirs.sort();
            assert!(!theirs.is_empty(), "{at}");
            assert_eq!(lengths_of(&run, name), theirs, "{at} lengths");
            reads += theirs
                .iter()
                .map(|row| row[2].parse::<u64>().expect("a count"))
                .sum::<u64>();
        }
        // The names are all reference sequences with reads, so their reads
        // are all reads.
        let all: u64 = lengths_of(&run, "all")
            .iter()
            .map(|row| row[2].parse::<u64>().expect("a count"))
            .sum();
        assert_eq!(reads, all, "{case}");
        assert_eq!(run.json()["reads"]["used"], all, "{case}");
    }
}

/// `frequencies.tsv` against the Java tool's `5pCtoT_freq.txt` and
/// `3pGtoA_freq.txt`. Both tools divide the same two integers, so the numbers
/// have to be equal as doubles.
#[test]
fn damage_frequencies_are_the_java_tools_where_the_conventions_agree() {
    for (case, input, reference) in AGREEING {
        let run = agreeing("frequencies", case, input, reference);
        let ours = run.table("frequencies.tsv");
        assert_eq!(ours.len(), 200, "{case}");
        for (file, end, column) in [
            ("5pCtoT_freq.txt", "5p", "C>T"),
            ("3pGtoA_freq.txt", "3p", "G>A"),
        ] {
            let theirs = java(case, file);
            assert_eq!(theirs.len(), 25, "{case} {file}");
            for row in theirs {
                let mine = ours
                    .iter()
                    .find(|r| r["end"] == end && r["position"] == row[0])
                    .unwrap_or_else(|| panic!("{case} {file}: no position {}", row[0]));
                let java: f64 = row[1].parse().expect("a Java double");
                // The Java tool writes 0.0 where nothing can be divided.
                let native: f64 = match mine[column].as_str() {
                    "NA" => 0.0,
                    text => text.parse().expect("a frequency"),
                };
                assert_eq!(native.to_bits(), java.to_bits(), "{case} {file} {}", row[0]);
            }
        }
        // The same numbers are in the summary file.
        let json = run.json();
        for end in ["5p", "3p"] {
            for column in ["C>T", "G>A"] {
                let curve = json["strata"][0]["damage"][end][column]
                    .as_array()
                    .unwrap_or_else(|| panic!("{case}: no curve {end} {column}"));
                assert_eq!(curve.len(), 100, "{case} {end} {column}");
                let rows = ours.iter().filter(|r| r["end"] == end);
                for (value, row) in curve.iter().zip(rows) {
                    match row[column].as_str() {
                        "NA" => assert!(value.is_null(), "{case} {end} {column}"),
                        text => {
                            assert_eq!(value.as_f64(), text.parse().ok(), "{case} {end} {column}")
                        }
                    }
                }
            }
        }
    }
}

/// `lengths.tsv` against `lgdistribution.txt` and `composition.tsv` against
/// `DNA_composition_sample.txt`.
#[test]
fn lengths_and_composition_are_the_java_tools_where_the_conventions_agree() {
    for (case, input, reference) in AGREEING {
        let run = agreeing("lengths", case, input, reference);

        let ours = lengths_of(&run, "all");
        let mut theirs = java(case, "lgdistribution.txt");
        theirs.sort();
        assert!(!ours.is_empty(), "{case}");
        assert_eq!(ours, theirs, "{case} lengths");

        let ours: BTreeMap<(String, String, String), Vec<String>> = run
            .table("composition.tsv")
            .iter()
            .map(|row| {
                let key = (
                    row["end"].clone(),
                    row["strand"].clone(),
                    row["position"].clone(),
                );
                let bases = ["A", "C", "G", "T"].map(|base| row[base].clone()).to_vec();
                (key, bases)
            })
            .collect();
        let theirs = java(case, "DNA_composition_sample.txt");
        assert_eq!(theirs.len(), 400, "{case}");
        for row in theirs {
            let key = (row[1].clone(), row[2].clone(), row[3].clone());
            assert_eq!(ours[&key], row[4..8], "{case} composition {key:?}");
        }
    }
}

/// D-01. The Java tool writes 0 for every edit distance. The fixtures carry an
/// `NM` tag that the generator computed, and the native table has to agree
/// with it.
#[test]
fn edit_distances_are_those_of_the_nm_tags() {
    for input in ["basic.sam", "two_refs.sam", "indels.sam"] {
        let mut expected: BTreeMap<u32, u64> = BTreeMap::new();
        let text = fs::read_to_string(fixture(input)).expect("fixture");
        for line in text.lines().filter(|line| !line.starts_with('@')) {
            let nm = line
                .split('\t')
                .find_map(|field| field.strip_prefix("NM:i:"))
                .unwrap_or_else(|| panic!("{input}: a read without NM"));
            *expected.entry(nm.parse().expect("a number")).or_default() += 1;
        }
        let run = profile(&format!("nm-{input}"), input, &[]);
        assert!(run.output.status.success(), "{input}: {}", run.stderr());
        let ours: BTreeMap<u32, u64> = run
            .table("edit_distance.tsv")
            .iter()
            .map(|row| {
                (
                    row["edit_distance"].parse().expect("a distance"),
                    row["count"].parse().expect("a count"),
                )
            })
            .collect();
        assert_eq!(ours, expected, "{input}");
    }
    // The Java tool's table for the first of them has only zeros.
    assert!(
        java("basic", "editDistance.txt")
            .iter()
            .all(|row| row[1] == "0")
    );
}

/// D-08. Of the eight reads of the fixture, one each is unmapped, secondary,
/// supplementary, QC-fail and duplicate. The Java tool leaves out only the
/// unmapped one.
#[test]
fn filtered_flags() {
    let run = profile("flags", "flags.sam", &[]);
    assert!(run.output.status.success(), "{}", run.stderr());
    let reads = &run.json()["reads"];
    assert_eq!(reads["records"], 8);
    assert_eq!(reads["used"], 3);
    for flag in [
        "unmapped",
        "secondary",
        "supplementary",
        "qc_fail",
        "duplicate",
    ] {
        assert_eq!(reads["filtered"][flag], 1, "{flag}");
    }
    // The three that are left are 40, 46 and 47 bases long. The last two are
    // the two reads of a proper pair with a template length of 0, so as the
    // ends of a fragment they give no length.
    let lengths = |run: &Run| -> Vec<String> {
        run.table("lengths.tsv")
            .iter()
            .map(|row| row["length"].clone())
            .collect()
    };
    assert_eq!(lengths(&run), ["40"]);
    assert_eq!(
        (reads["first_mates"].as_u64(), reads["last_mates"].as_u64()),
        (Some(1), Some(1))
    );
    let as_reads = profile("flags-as-reads", "flags.sam", &["--pairs", "reads"]);
    assert_eq!(lengths(&as_reads), ["40", "46", "47"]);
    assert_eq!(as_reads.json()["reads"]["first_mates"], 0);
    assert_eq!(java("flags", "lgdistribution.txt").len(), 7);
    assert!(run.stderr().contains("1 left out: duplicate"));
}

/// D-07. Four reads of 40 aligned and 5 clipped bases, without mismatches.
/// Clipped bases shift the positions and are not counted; the Java tool counts
/// them as bases of the read and as mismatches.
#[test]
fn soft_clips() {
    let run = profile("softclip", "softclip.sam", &[]);
    assert!(run.output.status.success(), "{}", run.stderr());
    let rows = run.table("edit_distance.tsv");
    assert_eq!(rows.len(), 1);
    assert_eq!(
        (rows[0]["edit_distance"].as_str(), rows[0]["count"].as_str()),
        ("0", "4")
    );
    assert!(
        run.table("lengths.tsv")
            .iter()
            .all(|row| row["length"] == "45")
    );

    // Forward strand, 5' end: one read is clipped there and one is not, so
    // positions 1 to 5 hold one base and position 6 two. The same on the
    // reverse strand, where the 5' end is the right end of the alignment.
    let composition = run.table("composition.tsv");
    let bases = |end: &str, strand: &str, position: &str| -> u64 {
        let row = composition
            .iter()
            .find(|r| r["end"] == end && r["strand"] == strand && r["position"] == position)
            .expect("a row");
        ["A", "C", "G", "T", "N"]
            .iter()
            .map(|base| row[*base].parse::<u64>().expect("count"))
            .sum()
    };
    for strand in ["+", "-"] {
        for end in ["5p", "3p"] {
            for position in ["1", "5"] {
                assert_eq!(bases(end, strand, position), 1, "{end} {strand} {position}");
            }
            assert_eq!(bases(end, strand, "6"), 2, "{end} {strand} 6");
        }
    }
    // Nothing but matches was counted.
    assert_eq!(run.count(|row| row["reference"] != row["read"]), 0);
    // The Java tool has every clipped base as a mismatch: distance 5 for each read.
    assert_eq!(java("softclip", "editDistance.txt"), [["5.0", "0"]]);
}

/// D-05 and D-06. Eight reads with one inserted base each, every base on both
/// strands, and three reads with deletions of 2, 2 and 1 bases. All are ten
/// bases into the stored read. The Java tool counts no deletion and no
/// inserted `T`.
#[test]
fn insertions_and_deletions() {
    // The reads are 40 and 41 bases long; a window of 50 sees each event from both ends.
    let run = profile("indels", "indels.sam", &["--window", "50"]);
    assert!(run.output.status.success(), "{}", run.stderr());
    let at = |end: &'static str, strand: &'static str, position: &'static str| {
        move |row: &BTreeMap<String, String>| {
            row["end"] == end && row["strand"] == strand && row["position"] == position
        }
    };
    // Forward strand: the inserted base is the eleventh from the 5' end.
    for base in ["A", "C", "G", "T"] {
        let inserted = run.count(|row| {
            at("5p", "+", "11")(row) && row["reference"] == "-" && row["read"] == base
        });
        assert_eq!(inserted, 1, "inserted {base}, forward");
    }
    // Reverse strand: stored base 11 of 41 is the eleventh from the 3' end of
    // the molecule, and is seen as its complement.
    for base in ["A", "C", "G", "T"] {
        let inserted = run.count(|row| {
            at("3p", "-", "11")(row) && row["reference"] == "-" && row["read"] == base
        });
        assert_eq!(inserted, 1, "inserted {base}, reverse");
    }
    assert_eq!(
        run.count(|row| row["reference"] == "-"),
        16,
        "eight bases, seen from both ends"
    );

    // Deletions lie between the tenth and the eleventh base: 2 + 1 deleted
    // bases on the forward strand, 2 on the reverse strand.
    assert_eq!(
        run.count(|row| at("5p", "+", "11")(row) && row["read"] == "-"),
        3
    );
    assert_eq!(
        run.count(|row| at("3p", "-", "11")(row) && row["read"] == "-"),
        2
    );
    assert_eq!(
        run.count(|row| row["read"] == "-"),
        10,
        "five bases, seen from both ends"
    );

    // A deleted base is not a base of the read: it is in no composition and in
    // no denominator of a frequency. At position 11 of the 5' end, two A and
    // one C of the reference are deleted on the forward strand.
    assert!(
        run.table("composition.tsv")
            .iter()
            .all(|row| row["N"] == "0")
    );
    let frequencies = run.table("frequencies.tsv");
    for row in &frequencies {
        for base in ["A", "C", "G", "T"] {
            let covered = run.count(|r| {
                r["end"] == row["end"]
                    && r["position"] == row["position"]
                    && r["reference"] == base
                    && ["A", "C", "G", "T"].contains(&r["read"].as_str())
            });
            assert_eq!(
                row[base].parse::<u64>().ok(),
                Some(covered),
                "{row:?} {base}"
            );
        }
    }
    let deleted_a =
        run.count(|row| at("5p", "+", "11")(row) && row["reference"] == "A" && row["read"] == "-");
    assert_eq!(deleted_a, 2);
}

/// Without `MD` tags the reference is needed, and with it the tables are those
/// of the same reads with tags.
#[test]
fn reads_without_md_tags() {
    let without = profile("no-md-no-reference", "basic_chrT_no_md.sam", &[]);
    assert_eq!(
        without.output.status.code(),
        Some(2),
        "{}",
        without.stderr()
    );
    assert!(
        without
            .stderr()
            .contains("has no MD tag; give the reference"),
        "{}",
        without.stderr()
    );
    assert!(!without.directory.exists(), "files were written");

    // Without the reference bases next to the reads, which the reads with tags
    // have no reference for.
    let mut reference = with_reference("chrT.fa");
    reference.extend(["--around".to_owned(), "0".to_owned()]);
    let reference: Vec<&str> = reference.iter().map(String::as_str).collect();
    let from_reference = profile("no-md-reference", "basic_chrT_no_md.sam", &reference);
    assert!(
        from_reference.output.status.success(),
        "{}",
        from_reference.stderr()
    );
    let from_md = profile("md", "basic_chrT.sam", &[]);
    for file in [
        "frequencies.tsv",
        "lengths.tsv",
        "edit_distance.tsv",
        "composition.tsv",
    ] {
        assert_eq!(from_reference.text(file), from_md.text(file), "{file}");
    }
    // The summary file holds `counts.tsv` too, which is compared below.
    let without_counts = |run: &Run| -> Value {
        let mut strata = run.json()["strata"].clone();
        for stratum in strata.as_array_mut().expect("strata") {
            stratum.as_object_mut().expect("a stratum").remove("counts");
        }
        strata
    };
    assert_eq!(without_counts(&from_reference), without_counts(&from_md));

    // The counts are the same once the context is left aside. The context is
    // not: an MD tag says nothing about the bases next to the alignment, so a
    // C or G at its edge is of unknown context there and of known context here.
    let without_context = |run: &Run| -> BTreeMap<Vec<String>, u64> {
        let mut counts = BTreeMap::new();
        for row in run.table("counts.tsv") {
            let key = ["end", "strand", "position", "reference", "read"]
                .map(|column| row[column].clone())
                .to_vec();
            *counts.entry(key).or_default() += row["count"].parse::<u64>().expect("a count");
        }
        counts
    };
    assert_eq!(without_context(&from_reference), without_context(&from_md));
    let unknown = |run: &Run| run.count(|row| row["context"] == "unknown");
    assert_eq!(unknown(&from_reference), 0);
    assert!(unknown(&from_md) > 0);

    // With the reference bases next to the reads, the reads with tags have
    // their neighbours from the reference too, and so the same contexts.
    let flanked = with_reference("chrT.fa");
    let flanked: Vec<&str> = flanked.iter().map(String::as_str).collect();
    let md_flanked = profile("md-reference-flanked", "basic_chrT.sam", &flanked);
    let reference_flanked = profile("no-md-reference-flanked", "basic_chrT_no_md.sam", &flanked);
    assert_eq!(
        md_flanked.text("counts.tsv"),
        reference_flanked.text("counts.tsv")
    );
    assert_eq!(unknown(&md_flanked), 0);
    assert_eq!(
        reference_flanked.text("counts.tsv"),
        from_reference.text("counts.tsv")
    );
    // Without them too, the bases of reads with tags come from the reference.
    let md_around_0 = profile("md-reference-around-0", "basic_chrT.sam", &reference);
    assert_eq!(
        md_around_0.text("counts.tsv"),
        from_reference.text("counts.tsv")
    );
    assert_eq!(md_around_0.json()["reads"]["md_differs_from_reference"], 0);
}

/// With a reference, the bases of a read come from it also when the read has
/// a usable `MD` tag. A tag that gives other bases is counted and named on
/// standard error and in the report.
#[test]
fn the_reference_wins_over_md_tags() {
    // read036 matches chrT over 68 bases; its tag is made to claim a C where
    // the reference has the read's A at the first base.
    let original = fs::read_to_string(fixture("basic_chrT.sam")).expect("the fixture");
    assert!(original.contains("NM:i:0\tMD:Z:68\n"));
    let line = original
        .lines()
        .find(|line| line.starts_with("read036\t"))
        .expect("read036");
    let wrong_line = line.replace("NM:i:0\tMD:Z:68", "NM:i:1\tMD:Z:0C67");
    let wrong = original.replacen(line, &wrong_line, 1);
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR")).join("profile-inputs");
    fs::create_dir_all(&directory).expect("a directory");
    let input = directory.join("wrong_md.sam");
    fs::write(&input, wrong).expect("written");
    let input = input.to_str().expect("UTF-8");

    let reference = with_reference("chrT.fa");
    let reference: Vec<&str> = reference.iter().map(String::as_str).collect();
    let right = profile("md-right", "basic_chrT.sam", &reference);
    let wrong = profile("md-wrong", input, &reference);
    assert!(wrong.output.status.success(), "{}", wrong.stderr());
    for file in ["counts.tsv", "frequencies.tsv", "edit_distance.tsv"] {
        assert_eq!(wrong.text(file), right.text(file), "{file}");
    }
    let reads = |run: &Run| run.json()["reads"].clone();
    assert_eq!(reads(&right)["md_differs_from_reference"], 0);
    assert_eq!(reads(&wrong)["md_differs_from_reference"], 1);
    assert!(
        wrong
            .stderr()
            .contains("warning: 1 with an MD tag that gives other bases than the reference"),
        "{}",
        wrong.stderr()
    );
    assert!(!right.stderr().contains("other bases than the reference"));
    let page = wrong.text("report.html");
    assert!(page.contains("reads whose MD tag gives other bases than the reference"));
    assert!(
        !right
            .text("report.html")
            .contains("other bases than the reference")
    );
    // Without a reference the tag gives the bases, and the read shows a C>T.
    let tagged = profile("md-wrong-no-reference", input, &[]);
    let untagged = profile("md-right-no-reference", "basic_chrT.sam", &[]);
    assert_ne!(tagged.text("counts.tsv"), untagged.text("counts.tsv"));
    assert_eq!(reads(&tagged)["md_differs_from_reference"], 0);
}

/// D-17. Six of the eight reads have an `MD` tag that does not fit them.
/// Without a reference they are skipped and named; with one, their bases come
/// from it and every read is counted once.
#[test]
fn md_tags_that_do_not_fit() {
    let without = profile("md-malformed", "md_malformed.sam", &[]);
    assert!(without.output.status.success(), "{}", without.stderr());
    let reads = &without.json()["reads"];
    let skipped = reads["skipped"]["md_unusable"].as_u64().expect("a count");
    assert_eq!(reads["records"], 8);
    assert_eq!(reads["used"].as_u64().expect("a count") + skipped, 8);
    assert!(skipped >= 4, "{skipped} skipped");
    assert!(
        without.stderr().contains("md_too_short: "),
        "{}",
        without.stderr()
    );
    // The two good reads are counted in any case.
    let lengths: Vec<String> = without
        .table("lengths.tsv")
        .iter()
        .map(|row| row["length"].clone())
        .collect();
    assert!(
        lengths.contains(&"30".to_owned()) && lengths.contains(&"36".to_owned()),
        "{lengths:?}"
    );

    let reference = with_reference("masked.fa");
    let reference: Vec<&str> = reference.iter().map(String::as_str).collect();
    let with = profile("md-malformed-reference", "md_malformed.sam", &reference);
    assert!(with.output.status.success(), "{}", with.stderr());
    let reads = &with.json()["reads"];
    assert_eq!(reads["used"], 8);
    assert_eq!(reads["md_replaced_by_reference"].as_u64(), Some(skipped));
    assert_eq!(reads["skipped"]["md_unusable"], 0);

    // The arrangement in which the Java tool counts a read's length twice.
    let twice = profile(
        "md-run-over-deletion",
        "md_run_over_deletion_clipped.sam",
        &reference,
    );
    assert!(twice.output.status.success(), "{}", twice.stderr());
    let lengths: Vec<(String, String)> = twice
        .table("lengths.tsv")
        .iter()
        .map(|row| (row["length"].clone(), row["count"].clone()))
        .collect();
    assert_eq!(
        lengths,
        [
            ("22".to_owned(), "1".to_owned()),
            ("30".to_owned(), "1".to_owned())
        ]
    );
    let java_reads: u64 = java("md-run-over-deletion-clipped", "lgdistribution.txt")
        .iter()
        .map(|row| row[2].parse::<u64>().expect("a count"))
        .sum();
    assert_eq!(
        java_reads, 3,
        "the Java tool has three lengths for two reads"
    );
}

/// D-18. Reads without `MD` tag on a reference with lowercase letters,
/// ambiguity codes and a run of `N`. The Java tool leaves a mismatch on a
/// lowercase base out of its counts and skips four of the reads.
#[test]
fn reference_letters_other_than_uppercase_acgt() {
    let reference = with_reference("masked.fa");
    let reference: Vec<&str> = reference.iter().map(String::as_str).collect();
    let run = profile("masked", "no_md_masked.sam", &reference);
    assert!(run.output.status.success(), "{}", run.stderr());
    let reads = &run.json()["reads"];
    assert_eq!(reads["records"], 15);
    // Only the read that runs past the end of its sequence is skipped.
    assert_eq!(reads["used"], 14);
    assert_eq!(reads["skipped"]["past_reference_end"], 1);
    assert!(run.stderr().contains("past_the_end: "), "{}", run.stderr());

    // No lowercase letter reaches a table.
    let counts = run.table("counts.tsv");
    assert!(counts.iter().all(|row| {
        ["A", "C", "G", "T", "N", "-"].contains(&row["reference"].as_str())
            && ["A", "C", "G", "T", "N", "-"].contains(&row["read"].as_str())
    }));
    // masked_mismatch_fwd: read base 11 is G on a lowercase t of the reference.
    assert_eq!(
        run.count(|row| {
            row["end"] == "5p"
                && row["strand"] == "+"
                && row["position"] == "11"
                && row["reference"] == "T"
                && row["read"] == "G"
        }),
        1
    );
    // Ambiguity codes and N of the reference are counted as N.
    assert!(run.count(|row| row["reference"] == "N") > 0);
    // n_reference_read_n has N at its bases 16 to 19, and iupac_read_r an R,
    // which is not one of the four bases either, at its base 16.
    let n: Vec<(String, String)> = run
        .table("composition.tsv")
        .iter()
        .filter(|row| row["end"] == "5p" && row["N"] != "0" && !row["position"].starts_with('-'))
        .map(|row| (row["position"].clone(), row["N"].clone()))
        .collect();
    let expected: Vec<(String, String)> = (16..=19)
        .map(|p| (p.to_string(), if p == 16 { "2" } else { "1" }.to_owned()))
        .collect();
    assert_eq!(n, expected);
}

/// The same reads as SAM and as BAM give the same files.
#[test]
fn sam_and_bam_agree() {
    for name in ["flags", "indels", "softclip", "two_refs", "md_shapes"] {
        let sam = profile(&format!("sam-{name}"), &format!("{name}.sam"), &[]);
        let bam = profile(&format!("bam-{name}"), &format!("bam/{name}.bam"), &[]);
        assert!(sam.output.status.success(), "{name}: {}", sam.stderr());
        assert!(bam.output.status.success(), "{name}: {}", bam.stderr());
        for file in [
            "counts.tsv",
            "frequencies.tsv",
            "lengths.tsv",
            "edit_distance.tsv",
            "composition.tsv",
        ] {
            assert_eq!(sam.text(file), bam.text(file), "{name} {file}");
        }
        assert_eq!(sam.json()["reads"], bam.json()["reads"], "{name}");
        assert_eq!(sam.json()["strata"], bam.json()["strata"], "{name}");
    }
}

/// The summary file says what ran and with which settings.
#[test]
fn summary_file() {
    let run = profile("summary", "basic.sam", &["--window", "7"]);
    assert!(run.output.status.success(), "{}", run.stderr());
    let json = run.json();
    assert_eq!(json["tool_name"], "damageprofiler-rs");
    assert_eq!(json["tool_version"], env!("CARGO_PKG_VERSION"));
    assert_eq!(json["format_version"], "1.7");
    assert!(
        json["input"]
            .as_str()
            .is_some_and(|input| input.ends_with("basic.sam"))
    );
    assert!(json["reference"].is_null());
    assert_eq!(json["settings"]["window"], 7);
    // No reference, so no bases next to the reads.
    assert_eq!(json["settings"]["around"], 0);
    assert!(json["reference_composition"].is_null());
    assert_eq!(json["settings"]["positions"], "native");
    let stratum = &json["strata"][0];
    assert_eq!(stratum["name"], "all");
    assert_eq!(stratum["reads"], 60);
    // 31 forward and 29 reverse reads, as in the Java tool's tables.
    assert_eq!(stratum["reads_forward"], 31);
    assert_eq!(stratum["reads_reverse"], 29);
    assert_eq!(
        stratum["damage"]["3p"]["G>A"].as_array().map(Vec::len),
        Some(7)
    );
    // A double-stranded library without UDG unless told otherwise: its
    // damage is the C>T and G>A of every context.
    assert_eq!(json["settings"]["library"], "ds");
    assert_eq!(json["settings"]["treatment"], "none");
    let deamination = &stratum["deamination"];
    assert_eq!(deamination["5p"]["substitution"], "C>T");
    assert_eq!(deamination["3p"]["substitution"], "G>A");
    assert_eq!(
        deamination["5p"]["frequencies"],
        stratum["damage"]["5p"]["C>T"]
    );
    assert_eq!(
        deamination["3p"]["frequencies"],
        stratum["damage"]["3p"]["G>A"]
    );
    assert_eq!(run.table("frequencies.tsv").len(), 14);
    assert_eq!(run.table("composition.tsv").len(), 28);
    assert!(run.count(|row| row["position"].parse::<u32>().expect("a position") > 7) == 0);

    // Mean, median and standard deviation of the lengths in lengths.tsv.
    let mut lengths: Vec<f64> = Vec::new();
    for row in run.table("lengths.tsv") {
        let count: usize = row["count"].parse().expect("a count");
        lengths.extend(std::iter::repeat_n(
            row["length"].parse::<f64>().expect("a length"),
            count,
        ));
    }
    lengths.sort_by(f64::total_cmp);
    let n = lengths.len() as f64;
    let mean = lengths.iter().sum::<f64>() / n;
    let variance = lengths.iter().map(|l| (l - mean) * (l - mean)).sum::<f64>() / (n - 1.0);
    let median = f64::midpoint(lengths[29], lengths[30]);
    let length = &stratum["length"];
    let close = |value: &Value, expected: f64| {
        let value = value.as_f64().expect("a number");
        assert!((value - expected).abs() < 1e-9, "{value} is not {expected}");
    };
    close(&length["mean"], mean);
    close(&length["std_dev"], variance.sqrt());
    close(&length["median"], median);
    close(&length["min"], lengths[0]);
    close(&length["max"], lengths[59]);
}

/// D-11. Nothing to count: a file with a header and no reads, as SAM and as
/// BAM, and a file whose reads are all unmapped. The tables have their header
/// line and no counts, the summary file says so, and the exit code is 0.
#[test]
fn no_reads() {
    for (input, records) in [
        ("header_only.sam", 0),
        ("bam/header_only.bam", 0),
        ("only_unmapped.sam", 2),
    ] {
        let run = profile(&format!("no-reads-{}", input.replace('/', "-")), input, &[]);
        assert!(run.output.status.success(), "{input}: {}", run.stderr());
        assert!(run.stderr().contains("no reads to count"), "{input}");
        let json = run.json();
        assert_eq!(json["reads"]["records"], records, "{input}");
        assert_eq!(json["reads"]["used"], 0, "{input}");
        assert_eq!(json["reads"]["filtered"]["unmapped"], records, "{input}");
        let stratum = &json["strata"][0];
        assert_eq!(stratum["reads"], 0, "{input}");
        assert!(stratum["length"].is_null(), "{input}");
        for end in ["5p", "3p"] {
            for curve in ["C>T", "G>A"] {
                let values = stratum["damage"][end][curve].as_array().expect("a curve");
                assert_eq!(values.len(), 25, "{input}");
                assert!(values.iter().all(serde_json::Value::is_null), "{input}");
            }
        }
        for table in ["counts.tsv", "lengths.tsv", "edit_distance.tsv"] {
            assert!(run.table(table).is_empty(), "{input} {table}");
        }
        let frequencies = run.table("frequencies.tsv");
        assert_eq!(frequencies.len(), 50, "{input}");
        assert!(
            frequencies
                .iter()
                .all(|row| row["C>T"] == "NA" && row["C"] == "0"),
            "{input}"
        );
        let composition = run.table("composition.tsv");
        assert_eq!(composition.len(), 100, "{input}");
        assert!(
            composition.iter().all(|row| ["A", "C", "G", "T", "N"]
                .iter()
                .all(|base| row[*base] == "0")),
            "{input}"
        );
    }
}

/// One read. Forward: 42 bases with a C>T at its first base. Reverse: 38 bases
/// with a mismatch at the 5' end of the molecule. The statistics of one length
/// are that length, with a standard deviation of 0.
#[test]
fn a_single_read() {
    for (input, strand, length) in [
        ("single_fwd.sam", "+", 42.0),
        ("single_rev.sam", "-", 38.0),
        ("bam/single_fwd.bam", "+", 42.0),
    ] {
        let run = profile(
            &format!("single-{}", input.replace('/', "-")),
            input,
            &["--window", "50"],
        );
        assert!(run.output.status.success(), "{input}: {}", run.stderr());
        let json = run.json();
        assert_eq!(json["reads"]["used"], 1, "{input}");
        let statistics = &json["strata"][0]["length"];
        for key in ["mean", "median", "min", "max"] {
            assert_eq!(statistics[key].as_f64(), Some(length), "{input} {key}");
        }
        assert_eq!(statistics["std_dev"].as_f64(), Some(0.0), "{input}");
        let lengths = run.table("lengths.tsv");
        assert_eq!(lengths.len(), 1, "{input}");
        assert_eq!(lengths[0]["strand"], strand, "{input}");
        let distances = run.table("edit_distance.tsv");
        assert_eq!(
            (
                distances[0]["edit_distance"].as_str(),
                distances[0]["count"].as_str()
            ),
            ("1", "1"),
            "{input}"
        );

        // Every position of the read holds one base and no position beyond it.
        let total: u64 = run.count(|row| row["end"] == "5p");
        assert_eq!(total as f64, length, "{input}");
        assert_eq!(
            run.count(|row| row["position"].parse::<f64>().expect("a position") > length),
            0,
            "{input}"
        );
        // One mismatch, at position 1 of the 5' end.
        let mismatches = run
            .table("counts.tsv")
            .into_iter()
            .filter(|row| row["reference"] != row["read"] && row["end"] == "5p")
            .collect::<Vec<_>>();
        assert_eq!(mismatches.len(), 1, "{input}");
        assert_eq!(mismatches[0]["position"], "1", "{input}");
        assert_eq!(mismatches[0]["strand"], strand, "{input}");
    }
    // The forward read's mismatch is the C>T that damage makes.
    let run = profile("single-curve", "single_fwd.sam", &[]);
    let frequencies = run.table("frequencies.tsv");
    assert_eq!(frequencies[0]["C>T"], "1");
    assert_eq!(
        run.json()["strata"][0]["damage"]["5p"]["C>T"][0].as_f64(),
        Some(1.0)
    );
}

/// Four reads of 12, 15, 20 and 18 bases with a window of 25 positions: the
/// positions that no read reaches are in the tables with zeros and `NA`.
#[test]
fn reads_shorter_than_the_window() {
    let run = profile("short", "short_reads.sam", &[]);
    assert!(run.output.status.success(), "{}", run.stderr());
    let composition = run.table("composition.tsv");
    let bases = |end: &str, position: u32| -> u64 {
        composition
            .iter()
            .filter(|row| row["end"] == end && row["position"] == position.to_string())
            .flat_map(|row| {
                ["A", "C", "G", "T", "N"].map(|base| row[base].parse::<u64>().expect("a count"))
            })
            .sum()
    };
    for end in ["5p", "3p"] {
        for (position, reads) in [
            (1, 4),
            (12, 4),
            (13, 3),
            (15, 3),
            (16, 2),
            (18, 2),
            (19, 1),
            (20, 1),
            (21, 0),
            (25, 0),
        ] {
            assert_eq!(bases(end, position), reads, "{end} {position}");
        }
    }
    let frequencies = run.table("frequencies.tsv");
    assert_eq!(frequencies.len(), 50);
    for row in frequencies
        .iter()
        .filter(|row| row["position"].parse::<u32>().expect("a position") > 20)
    {
        assert!(
            ["A", "C", "G", "T"].iter().all(|base| row[*base] == "0"),
            "{row:?}"
        );
        assert_eq!(row["C>T"], "NA", "{row:?}");
    }
    let curve = &run.json()["strata"][0]["damage"]["5p"]["C>T"];
    assert!(curve[24].is_null());
    assert!(curve[0].is_number());
}

/// Errors on the command line are exit code 1, errors in the input exit code 2.
/// `--by` and `--min-reads-per-stratum`: six reads on `ref1` and four on
/// `ref10` (`tests/fixtures/make_edge.py`).
#[test]
fn groups_and_the_fewest_reads_a_group_needs() {
    let reads = |run: &Run| -> Vec<(String, String, String)> {
        run.table("strata.tsv")
            .iter()
            .map(|row| {
                (
                    row["stratum"].clone(),
                    row["reference"].clone(),
                    row["reads"].clone(),
                )
            })
            .collect()
    };
    let in_tables = |run: &Run| -> Vec<String> {
        let mut strata: Vec<String> = run
            .table("counts.tsv")
            .iter()
            .map(|row| row["stratum"].clone())
            .collect();
        strata.dedup();
        strata
    };
    let listed = [
        ("all", "all", "10"),
        ("ref1", "ref1", "6"),
        ("ref10", "ref10", "4"),
    ]
    .map(|(stratum, reference, reads)| {
        (stratum.to_owned(), reference.to_owned(), reads.to_owned())
    });

    let every = profile("groups-every", "prefix_refs.sam", &["--by", "reference"]);
    assert!(every.output.status.success(), "{}", every.stderr());
    assert_eq!(reads(&every), listed);
    assert_eq!(in_tables(&every), ["all", "ref1", "ref10"]);
    assert!(
        every
            .stderr()
            .contains("2 groups by reference; 2 with at least 1 read in the tables"),
        "{}",
        every.stderr()
    );
    let json = every.json();
    assert_eq!(json["settings"]["by"], serde_json::json!(["reference"]));
    assert_eq!(json["settings"]["min_reads_per_stratum"], 1);
    assert_eq!(json["strata_counted"], 2);
    assert_eq!(json["strata"][0]["name"], "all");
    assert!(json["strata"][0].get("keys").is_none());
    assert_eq!(json["strata"][2]["name"], "ref10");
    assert_eq!(json["strata"][2]["keys"]["reference"], "ref10");
    assert_eq!(json["strata"][2]["reads"], 4);
    assert_eq!(json["strata"][2]["reads_reverse"], 4);

    let some = profile(
        "groups-some",
        "prefix_refs.sam",
        &["--by", "reference", "--min-reads-per-stratum", "5"],
    );
    assert!(some.output.status.success(), "{}", some.stderr());
    // The small group is still counted and listed.
    assert_eq!(reads(&some), listed);
    assert_eq!(in_tables(&some), ["all", "ref1"]);
    assert!(
        some.stderr()
            .contains("2 groups by reference; 1 with at least 5 reads in the tables"),
        "{}",
        some.stderr()
    );
    let json = some.json();
    assert_eq!(json["settings"]["min_reads_per_stratum"], 5);
    assert_eq!(json["strata_counted"], 2);
    assert_eq!(json["strata"].as_array().expect("a list").len(), 2);
    // What is written for all reads does not depend on the groups.
    for name in ["counts.tsv", "frequencies.tsv", "lengths.tsv"] {
        let of_all = |run: &Run| -> Vec<String> {
            run.text(name)
                .lines()
                .filter(|line| line.starts_with("all\t"))
                .map(str::to_owned)
                .collect()
        };
        assert_eq!(of_all(&some), of_all(&every), "{name}");
    }

    // Without `--by` there is the one row. Every read has one mismatch: six
    // of 40 bases, 97.5 % identity, and four of 45 bases, 97.7 % rounded
    // down, so (6 * 97.5 + 4 * 97.7) / 10 = 97.58 on average.
    let none = profile("groups-none", "prefix_refs.sam", &[]);
    assert!(none.output.status.success(), "{}", none.stderr());
    assert_eq!(
        none.text("strata.tsv"),
        "stratum\treads\treads_forward\treads_reverse\tmean_edit_distance\tmean_identity\n\
         all\t10\t6\t4\t1\t97.58\n"
    );
    assert!(!none.stderr().contains(" by "), "{}", none.stderr());
    assert_eq!(none.json()["settings"]["by"], serde_json::json!([]));
    assert_eq!(none.json()["strata_counted"], 0);
}

/// `--max-reads`, `--subsample` and `--seed`: what the summary file and the
/// messages say. That the right reads are counted is tested in the library
/// (`tests/fewer_reads.rs`). All 60 reads of the fixture are counted when
/// nothing is asked for.
#[test]
fn fewer_reads() {
    let reads = |run: &Run| run.json()["reads"].clone();
    let settings = |run: &Run| run.json()["settings"].clone();

    let all = profile("fewer-all", "basic.sam", &[]);
    assert!(all.output.status.success(), "{}", all.stderr());
    assert!(settings(&all)["subsample"].is_null());
    assert!(settings(&all)["seed"].is_null());
    assert!(settings(&all)["max_reads"].is_null());
    assert_eq!(reads(&all)["records"], 60);
    assert_eq!(reads(&all)["used"], 60);
    assert_eq!(reads(&all)["not_sampled"], 0);
    assert_eq!(reads(&all)["stopped_at_max_reads"], false);
    assert!(!all.stderr().contains("--max-reads") && !all.stderr().contains("--subsample"));

    // The first ten reads: the input is read up to the tenth and no further.
    let ten = profile("fewer-ten", "basic.sam", &["--max-reads", "10"]);
    assert!(ten.output.status.success(), "{}", ten.stderr());
    assert_eq!(settings(&ten)["max_reads"], 10);
    assert_eq!(reads(&ten)["records"], 10);
    assert_eq!(reads(&ten)["used"], 10);
    assert_eq!(reads(&ten)["stopped_at_max_reads"], true);
    assert_eq!(ten.json()["strata"][0]["reads"], 10);
    assert!(
        ten.stderr().contains("10 of 10 records counted")
            && ten
                .stderr()
                .contains("stopped at 10 reads (--max-reads); the rest of the input was not read"),
        "{}",
        ten.stderr()
    );
    let lengths = |run: &Run| -> u64 {
        run.table("lengths.tsv")
            .iter()
            .map(|row| row["count"].parse::<u64>().expect("a count"))
            .sum()
    };
    assert_eq!(lengths(&ten), 10);

    // More than there are: everything is counted and nothing is said.
    let more = profile("fewer-more", "basic.sam", &["--max-reads", "61"]);
    assert!(more.output.status.success(), "{}", more.stderr());
    assert_eq!(reads(&more)["used"], 60);
    assert_eq!(reads(&more)["stopped_at_max_reads"], false);
    assert!(!more.stderr().contains("stopped"), "{}", more.stderr());
    for name in ["counts.tsv", "lengths.tsv", "composition.tsv"] {
        assert_eq!(more.text(name), all.text(name), "{name}");
    }

    // A share of the reads. Every record is either counted or not sampled.
    let half = profile(
        "fewer-half",
        "basic.sam",
        &["--subsample", "0.5", "--seed", "4"],
    );
    assert!(half.output.status.success(), "{}", half.stderr());
    assert_eq!(settings(&half)["subsample"], 0.5);
    assert_eq!(settings(&half)["seed"], 4);
    assert!(settings(&half)["max_reads"].is_null());
    let left_out = reads(&half)["not_sampled"].as_u64().expect("a number");
    let used = reads(&half)["used"].as_u64().expect("a number");
    assert_eq!(reads(&half)["records"], 60);
    assert_eq!(used + left_out, 60);
    // Sixty draws of one half: fewer than 10 or more than 50 is one in 10^8.
    assert!((10..=50).contains(&used), "{used}");
    assert_eq!(lengths(&half), used);
    assert!(
        half.stderr().contains(&format!(
            "{left_out} left out: not in the share of 0.5 (--subsample, seed 4)"
        )),
        "{}",
        half.stderr()
    );

    // The same again gives the same, another seed gives other reads, and the
    // seed is 0 if none is given.
    let again = profile(
        "fewer-again",
        "basic.sam",
        &["--subsample", "0.5", "--seed", "4"],
    );
    let other = profile(
        "fewer-other",
        "basic.sam",
        &["--subsample", "0.5", "--seed", "5"],
    );
    let unseeded = profile("fewer-unseeded", "basic.sam", &["--subsample", "0.5"]);
    let zero = profile(
        "fewer-zero",
        "basic.sam",
        &["--subsample", "0.5", "--seed", "0"],
    );
    assert_eq!(again.text("counts.tsv"), half.text("counts.tsv"));
    assert_ne!(other.text("counts.tsv"), half.text("counts.tsv"));
    assert_eq!(settings(&unseeded)["seed"], 0);
    assert_eq!(unseeded.text("counts.tsv"), zero.text("counts.tsv"));

    // All of them is a share too, and a seed alone changes nothing.
    let whole = profile("fewer-whole", "basic.sam", &["--subsample", "1"]);
    assert_eq!(reads(&whole)["not_sampled"], 0);
    assert_eq!(whole.text("counts.tsv"), all.text("counts.tsv"));
    let seed_only = profile("fewer-seed", "basic.sam", &["--seed", "9"]);
    assert!(seed_only.output.status.success(), "{}", seed_only.stderr());
    assert!(settings(&seed_only)["seed"].is_null());
    assert_eq!(seed_only.text("counts.tsv"), all.text("counts.tsv"));

    // Both: the first five of the share.
    let both = profile(
        "fewer-both",
        "basic.sam",
        &["--subsample", "0.5", "--seed", "4", "--max-reads", "5"],
    );
    assert!(both.output.status.success(), "{}", both.stderr());
    assert_eq!(reads(&both)["used"], 5);
    assert_eq!(reads(&both)["stopped_at_max_reads"], true);
    let seen = reads(&both)["records"].as_u64().expect("a number");
    let passed_over = reads(&both)["not_sampled"].as_u64().expect("a number");
    assert_eq!(seen, 5 + passed_over);
    assert!(seen < 60, "{seen}");
}

#[test]
fn errors() {
    let run = |arguments: &[&str]| -> Output {
        Command::cargo_bin("damageprofiler-rs")
            .expect("binary built")
            .arg("profile")
            .args(arguments)
            .current_dir(env!("CARGO_TARGET_TMPDIR"))
            .output()
            .expect("the command runs")
    };
    let basic = fixture("basic.sam");
    let basic = basic.to_str().expect("a path in UTF-8");
    for arguments in [
        vec!["-o", "profile/_errors"],
        vec!["-i", basic],
        vec!["-i", basic, "-o", "profile/_errors", "--window", "0"],
        vec!["-i", basic, "-o", "profile/_errors", "--min-mapq", "256"],
        // A key that is none, and a key twice.
        vec!["-i", basic, "-o", "profile/_errors", "--by", "lane"],
        vec![
            "-i",
            basic,
            "-o",
            "profile/_errors",
            "--by",
            "library,library",
        ],
        vec![
            "-i",
            basic,
            "-o",
            "profile/_errors",
            "--min-reads-per-stratum",
            "-1",
        ],
        // A share that is none, a number of reads that is none, and a seed
        // that is no whole number.
        vec!["-i", basic, "-o", "profile/_errors", "--subsample", "0"],
        vec!["-i", basic, "-o", "profile/_errors", "--subsample", "1.5"],
        vec!["-i", basic, "-o", "profile/_errors", "--subsample", "-0.1"],
        vec!["-i", basic, "-o", "profile/_errors", "--subsample", "half"],
        vec!["-i", basic, "-o", "profile/_errors", "--subsample", "nan"],
        vec!["-i", basic, "-o", "profile/_errors", "--max-reads", "0"],
        vec!["-i", basic, "-o", "profile/_errors", "--max-reads", "-3"],
        vec!["-i", basic, "-o", "profile/_errors", "--max-reads", "1.5"],
        vec!["-i", basic, "-o", "profile/_errors", "--seed", "-1"],
        vec!["-i", basic, "-o", "profile/_errors", "--seed", "x"],
        // A version of a format that is none, and a format without its
        // version.
        vec![
            "-i",
            basic,
            "-o",
            "profile/_errors",
            "--emit",
            "pmdtools-0.59",
        ],
        vec!["-i", basic, "-o", "profile/_errors", "--emit", "pmdtools"],
        vec!["-i", basic, "-o", "profile/_errors", "--emit", "mapdamage"],
        vec![
            "-i",
            basic,
            "-o",
            "profile/_errors",
            "--emit",
            "mapdamage-2.2.3,",
        ],
    ] {
        let output = run(&arguments);
        assert_eq!(output.status.code(), Some(1), "{arguments:?}");
    }
    for arguments in [
        vec!["-i", "no_such_file.bam", "-o", "profile/_errors"],
        vec![
            "-i",
            basic,
            "-o",
            "profile/_errors",
            "-r",
            "no_such_file.fa",
        ],
    ] {
        let output = run(&arguments);
        assert_eq!(output.status.code(), Some(2), "{arguments:?}");
        assert!(String::from_utf8_lossy(&output.stderr).contains("error: "));
    }
    assert!(
        !Path::new(env!("CARGO_TARGET_TMPDIR"))
            .join("profile/_errors")
            .exists()
    );
}

/// The bases of the sequences of a FASTA file by name: `A`, `C`, `G`, `T` in
/// either case and all others.
fn fasta_composition(name: &str) -> BTreeMap<String, [u64; 5]> {
    let text = fs::read_to_string(fixture(name)).expect("the FASTA file");
    let mut sequences = BTreeMap::new();
    let mut current: Option<String> = None;
    for line in text.lines() {
        if let Some(header) = line.strip_prefix('>') {
            let name = header.split_whitespace().next().expect("a name").to_owned();
            sequences.insert(name.clone(), [0u64; 5]);
            current = Some(name);
        } else if let Some(name) = &current {
            let counts = sequences.get_mut(name).expect("the sequence");
            for base in line.bytes() {
                let index = b"ACGT"
                    .iter()
                    .position(|known| *known == base.to_ascii_uppercase())
                    .unwrap_or(4);
                counts[index] += 1;
            }
        }
    }
    sequences
}

/// With a reference, the reference bases next to the reads are counted. For
/// reads without clipped ends they are those of mapDamage's `dnacomp.txt`,
/// which `tests/mapdamage.rs` holds against mapDamage 2.2.3, and the bases of
/// the reference sequence are those of the FASTA file.
#[test]
fn the_bases_next_to_the_reads() {
    let mut args = with_reference("ref1.fa");
    args.extend(["--emit", "mapdamage-2.2.3", "--no-plots", "--no-report"].map(str::to_owned));
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    let run = profile("flanks", "basic.sam", &args);
    assert!(run.output.status.success(), "{}", run.stderr());
    let json = run.json();
    assert_eq!(json["settings"]["around"], 10);

    // By end, strand and distance from the end: A, C, G, T.
    type Bases = BTreeMap<(String, String, u32), [u64; 4]>;
    let mut ours = Bases::new();
    for row in run.table("composition.tsv") {
        if let Some(distance) = row["position"].strip_prefix('-') {
            let key = (
                row["end"].clone(),
                row["strand"].clone(),
                distance.parse().expect("a position"),
            );
            ours.insert(
                key,
                ["A", "C", "G", "T"].map(|base| row[base].parse().expect("a count")),
            );
        }
    }
    assert_eq!(ours.len(), 2 * 2 * 10);
    let dnacomp = fs::read_to_string(
        run.directory
            .join("compat/mapdamage/results_basic/dnacomp.txt"),
    )
    .expect("dnacomp.txt");
    let mut theirs = Bases::new();
    for line in dnacomp
        .lines()
        .skip_while(|line| !line.starts_with("Chr\t"))
        .skip(1)
    {
        let fields: Vec<&str> = line.split('\t').collect();
        let position: i64 = fields[3].parse().expect("a position");
        // mapDamage's reference bases are before the 5' end and after the 3'
        // end, the latter at positive positions.
        let distance = match fields[1] {
            "5p" if position < 0 => -position,
            "3p" if position > 0 => position,
            _ => continue,
        };
        let key = (fields[1].to_owned(), fields[2].to_owned(), distance as u32);
        let sums = theirs.entry(key).or_insert([0; 4]);
        for (sum, count) in sums.iter_mut().zip(&fields[4..8]) {
            *sum += count.parse::<u64>().expect("a count");
        }
    }
    assert_eq!(ours, theirs);
    assert!(
        ours.values().flatten().sum::<u64>() > 500,
        "too few bases to tell"
    );

    let [a, c, g, t, n] = fasta_composition("ref1.fa")["ref1"];
    assert_eq!(
        json["reference_composition"],
        serde_json::json!({ "sequences": 1, "A": a, "C": c, "G": g, "T": t, "N": n })
    );
}

/// `--around` sets how many reference bases are counted, and needs a
/// reference unless it is 0. `dnacomp.txt` has mapDamage's 10 whatever it
/// says.
#[test]
fn the_number_of_bases_next_to_the_reads() {
    let without = profile("around-no-reference", "basic.sam", &["--around", "5"]);
    assert_eq!(
        without.output.status.code(),
        Some(1),
        "{}",
        without.stderr()
    );
    assert!(
        without.stderr().contains("--around 5 needs --reference"),
        "{}",
        without.stderr()
    );
    let zero = profile("around-0-no-reference", "basic.sam", &["--around", "0"]);
    assert!(zero.output.status.success(), "{}", zero.stderr());

    let negative = |run: &Run| -> Vec<String> {
        let mut positions: Vec<String> = run
            .table("composition.tsv")
            .into_iter()
            .filter(|row| row["position"].starts_with('-'))
            .map(|row| row["position"].clone())
            .collect();
        positions.sort();
        positions.dedup();
        positions
    };
    let dnacomp = |run: &Run| run.text("compat/mapdamage/results_basic/dnacomp.txt");
    let mut args = with_reference("ref1.fa");
    args.extend(["--emit", "mapdamage-2.2.3", "--no-plots", "--no-report"].map(str::to_owned));
    let default_args: Vec<&str> = args.iter().map(String::as_str).collect();
    let default = profile("around-default", "basic.sam", &default_args);
    assert!(default.output.status.success(), "{}", default.stderr());
    // Three comment lines, the column names, and a row for each end, strand
    // and position.
    assert_eq!(dnacomp(&default).lines().count(), 3 + 1 + 2 * 2 * (10 + 70));
    for (around, expected) in [("0", vec![]), ("3", vec!["-1", "-2", "-3"])] {
        let mut args = args.clone();
        args.extend(["--around".to_owned(), around.to_owned()]);
        let args: Vec<&str> = args.iter().map(String::as_str).collect();
        let run = profile(&format!("around-{around}"), "basic.sam", &args);
        assert!(run.output.status.success(), "{}", run.stderr());
        assert_eq!(negative(&run), expected, "--around {around}");
        let json = run.json();
        assert_eq!(json["settings"]["around"].to_string(), around);
        assert_eq!(json["reference_composition"].is_null(), around == "0");
        assert_eq!(dnacomp(&run), dnacomp(&default), "--around {around}");
    }
}

/// The reference bases next to the reads of each group add up to those of all
/// reads, whatever form the counters of a group have.
#[test]
fn groups_count_the_bases_next_to_their_reads() {
    let mut args = with_reference("two_refs.fa");
    args.extend(["--by", "reference", "--no-plots", "--no-report"].map(str::to_owned));
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    let run = profile("flanks-by-reference", "two_refs.sam", &args);
    assert!(run.output.status.success(), "{}", run.stderr());
    // By end, strand and position: A, C, G, T, N; all reads and the groups.
    type Bases = BTreeMap<(String, String, String), [u64; 5]>;
    let (mut all, mut groups) = (Bases::new(), Bases::new());
    let mut names = BTreeSet::new();
    for row in run.table("composition.tsv") {
        if !row["position"].starts_with('-') {
            continue;
        }
        let key = (
            row["end"].clone(),
            row["strand"].clone(),
            row["position"].clone(),
        );
        let counts =
            ["A", "C", "G", "T", "N"].map(|base| row[base].parse::<u64>().expect("a count"));
        let sums = if row["stratum"] == "all" {
            all.entry(key).or_insert([0; 5])
        } else {
            names.insert(row["stratum"].clone());
            groups.entry(key).or_insert([0; 5])
        };
        for (sum, count) in sums.iter_mut().zip(counts) {
            *sum += count;
        }
    }
    assert_eq!(names.len(), 2, "{names:?}");
    assert_eq!(all.len(), 2 * 2 * 10);
    assert_eq!(groups, all);
    assert!(all.values().flatten().sum::<u64>() > 0);
}

/// The bases of the reference are those of the sequences with counted reads,
/// not those of the whole FASTA file.
#[test]
fn the_reference_bases_are_those_of_the_sequences_with_reads() {
    let mut args = with_reference("two_refs.fa");
    args.extend(["--references", "ref1", "--no-plots", "--no-report"].map(str::to_owned));
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    let run = profile("genome-of-one-sequence", "two_refs.sam", &args);
    assert!(run.output.status.success(), "{}", run.stderr());
    let [a, c, g, t, n] = fasta_composition("two_refs.fa")["ref1"];
    assert_eq!(
        run.json()["reference_composition"],
        serde_json::json!({ "sequences": 1, "A": a, "C": c, "G": g, "T": t, "N": n })
    );
}

/// Reads in another order give the same tables. Reads on a sequence that comes
/// before the one of the read before them show that the input is not sorted by
/// position, and from then on only the bases around each read are read from
/// the reference.
#[test]
fn reads_in_any_order_give_the_same_tables() {
    let text = fs::read_to_string(fixture("two_refs.sam")).expect("the fixture");
    let (header, mut records): (Vec<&str>, Vec<&str>) =
        text.lines().partition(|line| line.starts_with('@'));
    records.reverse();
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR")).join("profile-order");
    fs::create_dir_all(&directory).expect("a directory");
    let reversed = directory.join("two_refs_reversed.sam");
    fs::write(
        &reversed,
        format!("{}\n{}\n", header.join("\n"), records.join("\n")),
    )
    .expect("the reversed file");

    let mut args = with_reference("two_refs.fa");
    args.extend(["--by", "reference", "--no-plots", "--no-report"].map(str::to_owned));
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    let sorted = profile("order-sorted", "two_refs.sam", &args);
    let other = profile("order-reversed", &reversed.to_string_lossy(), &args);
    for run in [&sorted, &other] {
        assert!(run.output.status.success(), "{}", run.stderr());
    }
    for file in [
        "counts.tsv",
        "frequencies.tsv",
        "lengths.tsv",
        "edit_distance.tsv",
        "composition.tsv",
        "strata.tsv",
    ] {
        assert_eq!(sorted.text(file), other.text(file), "{file}");
    }
    for key in ["reads", "reference_composition", "strata"] {
        assert_eq!(sorted.json()[key], other.json()[key], "{key}");
    }
    let sequences = fasta_composition("two_refs.fa");
    let total: u64 = sequences.values().flatten().sum();
    assert_eq!(sorted.json()["reference_composition"]["sequences"], 2);
    assert_eq!(
        ["A", "C", "G", "T", "N"]
            .iter()
            .map(|base| sorted.json()["reference_composition"][*base]
                .as_u64()
                .expect("a count"))
            .sum::<u64>(),
        total
    );
}
