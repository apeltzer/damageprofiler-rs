//! `profile --references`, `--references-file` and `--regions`: the reads of
//! some places.
//!
//! Which reads those are is tested in the library against the reads that
//! samtools takes (`damageprofiler-core/tests/reads_of_some_places.rs`).
//! Here it is the command: the same files, messages and exit code from SAM,
//! BAM and CRAM, with an index of any kind and without one, for any number
//! of threads; and what it says about names it does not know, about lists
//! that it cannot use, and about an index that is old, broken or another
//! file's.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::time::{Duration, SystemTime};

use assert_cmd::Command;

/// A file of the fixtures for the reads of some places.
fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/regions")
        .join(name)
        .canonicalize()
        .unwrap_or_else(|error| panic!("{name}: {error}"))
}

/// A fresh directory for one test.
fn scratch(test: &str) -> PathBuf {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("places")
        .join(test);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old directory removed");
    }
    fs::create_dir_all(&directory).expect("directory");
    directory
}

/// What a run left behind: exit code, standard error and files.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Outcome {
    code: Option<i32>,
    stderr: String,
    files: BTreeMap<String, String>,
}

/// The line that a run prints when it read its input by an index.
const BY_INDEX: &str = "  only the parts of the input that its index ";

impl Outcome {
    /// The index that the run says it read the input by.
    fn index(&self) -> Option<&str> {
        self.stderr.lines().find_map(|line| {
            line.strip_prefix(BY_INDEX)?
                .strip_suffix(" names were read")
        })
    }

    /// The outcome without the line about the index: what has to be the same
    /// with an index and without.
    fn apart_from_the_index(&self) -> Self {
        let stderr = self
            .stderr
            .lines()
            .filter(|line| !line.starts_with(BY_INDEX))
            .map(|line| format!("{line}\n"))
            .collect();
        Self {
            stderr,
            ..self.clone()
        }
    }

    fn is_error(&self, code: i32, messages: &[&str], what: &str) {
        assert_eq!(self.code, Some(code), "{what}: {}", self.stderr);
        assert!(self.stderr.contains("error: "), "{what}: {}", self.stderr);
        for message in messages {
            assert!(self.stderr.contains(message), "{what}: {}", self.stderr);
        }
        assert!(self.files.is_empty(), "{what}: output was written");
    }

    /// The number of records that the run says are in the selection.
    fn records(&self) -> u64 {
        let summary: serde_json::Value =
            serde_json::from_str(&self.files["out/damageprofiler-rs.json"]).expect("the summary");
        summary["reads"]["records"].as_u64().expect("a number")
    }
}

/// Says that a file was changed at `time`.
fn changed(path: &Path, time: SystemTime) {
    fs::File::options()
        .write(true)
        .open(path)
        .and_then(|file| file.set_modified(time))
        .expect("the time of the file is set");
}

/// Puts fixtures into a directory under other names: the input is `reads`
/// in every run, as its name is in the output. Each is as if it were written
/// now, so an index that is put after its input is not older than it: a copy
/// keeps the time of the fixture on some systems, and the fixtures of a
/// checkout have their times in no order.
fn put(directory: &Path, files: &[(&str, &str)]) {
    fs::create_dir_all(directory).expect("directory");
    for (name, as_name) in files {
        fs::copy(fixture(name), directory.join(as_name)).expect("a copy");
        changed(&directory.join(as_name), SystemTime::now());
    }
}

/// Runs `profile -i reads -o out` in a directory.
fn run(directory: &Path, more: &[&str]) -> Outcome {
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .current_dir(directory)
        .args(["profile", "-i", "reads", "-o", "out"])
        .args(more)
        .output()
        .expect("the command runs");
    let mut files = BTreeMap::new();
    let mut pending = vec![directory.join("out")];
    while let Some(next) = pending.pop() {
        let Ok(entries) = fs::read_dir(&next) else {
            continue;
        };
        for entry in entries {
            let path = entry.expect("an entry").path();
            if path.is_dir() {
                pending.push(path);
                continue;
            }
            let name = path.strip_prefix(directory).expect("a path below");
            let text = fs::read_to_string(&path).expect("a text file");
            files.insert(name.to_string_lossy().into_owned(), text);
        }
    }
    let _ = fs::remove_dir_all(directory.join("out"));
    Outcome {
        code: output.status.code(),
        stderr: String::from_utf8_lossy(&output.stderr).into_owned(),
        files,
    }
}

/// The BED files of the fixtures, under the names they have in a run.
const BEDS: [(&str, &str); 4] = [
    ("edges.bed", "edges.bed"),
    ("scattered.bed", "scattered.bed"),
    ("sites.bed", "sites.bed"),
    ("wide.bed", "wide.bed"),
];

/// What is asked for, and the list of the reads that samtools took with it.
const CHOICES: [(&[&str], &str); 6] = [
    (&["--regions", "edges.bed"], "edges"),
    (&["--regions", "scattered.bed"], "scattered"),
    (&["--regions", "sites.bed"], "sites"),
    (&["--regions", "wide.bed"], "wide"),
    (&["--references", "chrC,chrB"], "chrB_chrC"),
    (
        &["--references", "chrA", "--regions", "edges.bed"],
        "edges_on_chrA",
    ),
];

/// The input in each format, with each index that it can have: the fixture,
/// and the index with the name that it gets next to `reads`.
const INPUTS: [(&str, Option<(&str, &str)>); 10] = [
    ("reads.sam.gz", None),
    ("reads.bam", None),
    ("reads.bam", Some(("reads.bam.bai", "reads.bai"))),
    ("reads.bam", Some(("reads.bam.csi", "reads.csi"))),
    (
        "reads.blocks.bam",
        Some(("reads.blocks.bam.bai", "reads.bai")),
    ),
    (
        "reads.blocks.bam",
        Some(("reads.blocks.bam.csi", "reads.csi")),
    ),
    ("reads.cram", None),
    ("reads.cram", Some(("reads.cram.crai", "reads.crai"))),
    ("reads.slices.cram", None),
    (
        "reads.slices.cram",
        Some(("reads.slices.cram.crai", "reads.crai")),
    ),
];

/// Every format, every index and any number of threads give what the SAM
/// file gives on one thread, and the records in the selection are as many as
/// samtools took. With an index the run says so, and `--no-index` reads the
/// whole file.
#[test]
fn the_same_from_every_format_by_any_index_on_any_number_of_threads() {
    let directory = scratch("same");
    let mut by_index = 0;
    for (number, (input, index)) in INPUTS.iter().enumerate() {
        let here = directory.join(number.to_string());
        put(&here, &[(input, "reads")]);
        put(&here, &BEDS);
        if let Some((index, as_name)) = index {
            put(&here, &[(index, as_name)]);
        }
        for (choice, list) in CHOICES {
            let taken = fs::read_to_string(fixture(&format!("expected/{list}.txt")))
                .expect("the list")
                .lines()
                .count() as u64;
            let expected = {
                let first = directory.join("0");
                run(&first, choice)
            };
            assert_eq!(expected.code, Some(0), "{list}: {}", expected.stderr);
            assert_eq!(expected.records(), taken, "{list}");
            assert_eq!(expected.index(), None);
            for threads in ["1", "2", "16"] {
                let what = format!("{input} with {index:?}, {list}, {threads} threads");
                let outcome = run(&here, &[choice, &["--threads", threads][..]].concat());
                assert_eq!(outcome.apart_from_the_index(), expected, "{what}");
                assert_eq!(outcome.index(), index.map(|(_, name)| name), "{what}");
                by_index += usize::from(outcome.index().is_some());
                let whole = run(
                    &here,
                    &[choice, &["--threads", threads, "--no-index"][..]].concat(),
                );
                assert_eq!(whole, expected, "{what}, --no-index");
            }
        }
    }
    assert_eq!(by_index, 6 * CHOICES.len() * 3);
}

/// With groups, a share of the reads and a stop at a number of reads, an
/// index changes nothing either.
#[test]
fn an_index_changes_nothing_with_other_options() {
    let directory = scratch("options");
    for (number, (input, index)) in INPUTS.iter().enumerate() {
        let Some((index, as_name)) = index else {
            continue;
        };
        let here = directory.join(number.to_string());
        put(&here, &[(input, "reads"), (index, as_name)]);
        put(&here, &BEDS);
        for options in [
            &["--regions", "wide.bed", "--by", "reference"][..],
            &[
                "--regions",
                "scattered.bed",
                "--subsample",
                "0.5",
                "--seed",
                "3",
            ],
            &["--regions", "wide.bed", "--max-reads", "100"],
            &[
                "--references",
                "chrB",
                "--max-reads",
                "7",
                "--subsample",
                "0.3",
            ],
            &[
                "--regions",
                "edges.bed",
                "--window",
                "5",
                "--min-reads-per-stratum",
                "3",
            ],
        ] {
            for threads in ["1", "16"] {
                let more = [options, &["--threads", threads][..]].concat();
                let with = run(&here, &more);
                let without = run(&here, &[&more[..], &["--no-index"][..]].concat());
                let what = format!("{input} with {index}, {options:?}, {threads} threads");
                assert_eq!(with.code, Some(0), "{what}: {}", with.stderr);
                assert_eq!(with.index(), Some(*as_name), "{what}");
                assert_eq!(with.apart_from_the_index(), without, "{what}");
            }
        }
    }
}

/// The summary file says what was chosen, and nothing about an index.
#[test]
fn the_summary_names_the_places() {
    let directory = scratch("summary");
    put(
        &directory,
        &[("reads.bam", "reads"), ("reads.bam.bai", "reads.bai")],
    );
    put(&directory, &BEDS);
    let settings = |more: &[&str]| -> serde_json::Value {
        let outcome = run(&directory, more);
        assert_eq!(outcome.code, Some(0), "{}", outcome.stderr);
        let summary: serde_json::Value =
            serde_json::from_str(&outcome.files["out/damageprofiler-rs.json"]).expect("JSON");
        assert!(!outcome.files["out/damageprofiler-rs.json"].contains("index"));
        summary["settings"].clone()
    };
    let none = settings(&[]);
    assert!(none["references"].is_null() && none["regions"].is_null());
    // The names in the order of the header, each once; unknown ones not.
    let named = settings(&["--references", "chrC, chrB,chrC,chrQ"]);
    assert_eq!(named["references"], serde_json::json!(["chrB", "chrC"]));
    assert!(named["regions"].is_null());
    // Regions that overlap or touch are one: three of the eight of edges.bed
    // that are on sequences of the input make one of 110 positions.
    let regions = settings(&["--regions", "edges.bed"]);
    assert!(regions["references"].is_null());
    assert_eq!(
        regions["regions"],
        serde_json::json!({"file": "edges.bed", "regions": 6, "positions": 110 + 1 + 1 + 40_000 + 300})
    );
    let both = settings(&["--regions", "edges.bed", "--references", "chrA"]);
    assert_eq!(both["references"], serde_json::json!(["chrA"]));
    assert_eq!(
        both["regions"],
        serde_json::json!({"file": "edges.bed", "regions": 3, "positions": 111})
    );
}

/// Names can be given in a file, one on a line, which is the way for a name
/// with a comma in it.
#[test]
fn names_are_read_from_a_file() {
    let directory = scratch("names");
    put(&directory, &[("reads.bam", "reads")]);
    fs::write(directory.join("names.txt"), "chrC\n\n  chrB \r\n").expect("a list");
    let listed = run(&directory, &["--references-file", "names.txt"]);
    let given = run(&directory, &["--references", "chrB,chrC"]);
    assert_eq!(listed.code, Some(0), "{}", listed.stderr);
    assert_eq!(listed, given);
    assert!(listed.records() > 400);

    let both = run(
        &directory,
        &["--references-file", "names.txt", "--references", "chrB"],
    );
    assert_eq!(both.code, Some(1), "{}", both.stderr);
    assert!(both.files.is_empty());
}

/// A name that the input does not have chooses nothing and is told; when no
/// name is known or a list is empty, the run ends.
#[test]
fn names_that_the_input_does_not_have() {
    let directory = scratch("unknown");
    put(&directory, &[("reads.bam", "reads")]);
    put(&directory, &BEDS);

    let some = run(&directory, &["--references", "chrB,nope,chrZ,nope"]);
    assert_eq!(some.code, Some(0), "{}", some.stderr);
    assert!(
        some.stderr.starts_with(
            "warning: 2 names given with --references are not reference sequences of the \
             input and choose no reads: nope, chrZ\n"
        ),
        "{}",
        some.stderr
    );
    assert_eq!(some.files, run(&directory, &["--references", "chrB"]).files);

    // edges.bed has a region on chrZ.
    let in_regions = run(&directory, &["--regions", "edges.bed"]);
    assert!(
        in_regions.stderr.starts_with(
            "warning: 1 name in the regions is not a reference sequence of the input and \
             chooses no reads: chrZ\n"
        ),
        "{}",
        in_regions.stderr
    );

    let many: Vec<String> = (1..=25).map(|number| format!("contig{number}")).collect();
    fs::write(
        directory.join("many.txt"),
        format!("chrA\n{}\n", many.join("\n")),
    )
    .expect("a list");
    let listed = run(&directory, &["--references-file", "many.txt"]);
    assert_eq!(listed.code, Some(0), "{}", listed.stderr);
    assert!(
        listed.stderr.starts_with(
            "warning: 25 names of --references-file are not reference sequences of the input \
             and choose no reads: contig1, contig2, contig3, contig4, contig5, contig6, \
             contig7, contig8, contig9, contig10, and 15 more\n"
        ),
        "{}",
        listed.stderr
    );

    run(&directory, &["--references", "1,2,MT"]).is_error(
        2,
        &[
            "--references: no name is that of a reference sequence of the input",
            "3 names were given, the first is `1`; the input has 4, the first is `chrA`",
        ],
        "names of another reference",
    );
    fs::write(
        directory.join("other.bed"),
        "1\t5\t10\n1\t50\t100\nX\t1\t2\n",
    )
    .expect("a BED file");
    run(&directory, &["--regions", "other.bed"]).is_error(
        2,
        &[
            "other.bed (--regions): no region is on a reference sequence of the input",
            "2 names of sequences were given, the first is `1`",
        ],
        "regions of another reference",
    );
    run(&directory, &["--references", " , "]).is_error(
        2,
        &["--references: there is no name in it"],
        "no names",
    );
    fs::write(directory.join("empty.txt"), "\n\n").expect("a list");
    run(&directory, &["--references-file", "empty.txt"]).is_error(
        2,
        &["empty.txt (--references-file): there is no name in it"],
        "an empty list",
    );
    fs::write(directory.join("empty.bed"), "# nothing\ntrack name=none\n").expect("a BED file");
    run(&directory, &["--regions", "empty.bed"]).is_error(
        2,
        &["empty.bed (--regions): there is no region in it"],
        "an empty BED file",
    );
}

/// A list that cannot be read or is not what it should be ends the run with
/// the line that is wrong.
#[test]
fn lists_that_cannot_be_used() {
    let directory = scratch("lists");
    put(&directory, &[("reads.bam", "reads")]);
    run(&directory, &["--regions", "missing.bed"]).is_error(
        2,
        &["cannot read missing.bed (--regions): "],
        "a BED file that is not there",
    );
    run(&directory, &["--references-file", "missing.txt"]).is_error(
        2,
        &["cannot read missing.txt (--references-file): "],
        "a list that is not there",
    );
    for (text, says) in [
        (
            "chrA\t10\t20\nchrA\t30\n",
            "line 2: a region is a name, a start and an end, and this line has no end",
        ),
        (
            "chrA\tten\t20\n",
            "line 1: the start `ten` is not a whole number",
        ),
        (
            "chrA\t10\t20\n\nchrB\t30\t20\n",
            "line 3: the end 20 is before the start 30",
        ),
        (
            "chrA\t-5\t20\n",
            "line 1: the start `-5` is not a whole number",
        ),
    ] {
        fs::write(directory.join("bad.bed"), text).expect("a BED file");
        run(&directory, &["--regions", "bad.bed"]).is_error(
            2,
            &[&format!("bad.bed (--regions): {says}")],
            text,
        );
    }
}

/// Standard input has no index, and SAM text has none: both are read whole.
#[test]
fn a_stream_is_read_whole() {
    let directory = scratch("stream");
    put(
        &directory,
        &[("reads.bam", "reads"), ("reads.bam.bai", "reads.bai")],
    );
    put(&directory, &BEDS);
    let from_file = run(&directory, &["--regions", "scattered.bed"]);
    assert_eq!(from_file.index(), Some("reads.bai"));
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .current_dir(&directory)
        .args([
            "profile",
            "-i",
            "-",
            "-o",
            "out",
            "--regions",
            "scattered.bed",
        ])
        .write_stdin(fs::read(directory.join("reads")).expect("the input"))
        .output()
        .expect("the command runs");
    assert_eq!(output.status.code(), Some(0));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!stderr.contains(BY_INDEX), "{stderr}");
    for name in ["counts.tsv", "frequencies.tsv", "lengths.tsv"] {
        assert_eq!(
            fs::read_to_string(directory.join("out").join(name)).expect("a table"),
            from_file.files[&format!("out/{name}")],
            "{name}"
        );
    }
}

/// An index that was written before the input was last changed is used, and
/// the run warns: if the input is another since, reads are missed.
#[test]
fn an_index_older_than_the_input_is_used_with_a_warning() {
    let directory = scratch("older");
    put(
        &directory,
        &[("reads.cram", "reads"), ("reads.cram.crai", "reads.crai")],
    );
    put(&directory, &BEDS);
    let fresh = run(&directory, &["--regions", "scattered.bed"]);
    assert_eq!(fresh.code, Some(0), "{}", fresh.stderr);
    assert!(
        !fresh.stderr.contains("warning: the index"),
        "{}",
        fresh.stderr
    );

    changed(
        &directory.join("reads.crai"),
        SystemTime::now() - Duration::from_secs(3600),
    );
    let older = run(&directory, &["--regions", "scattered.bed"]);
    assert!(
        older.stderr.starts_with(
            "warning: the index reads.crai is older than the input. If the input was changed \
             since the index was written, reads are missing from the counts; --no-index reads \
             the whole input\n"
        ),
        "{}",
        older.stderr
    );
    assert_eq!(older.index(), Some("reads.crai"));
    assert_eq!(older.files, fresh.files);
    // Without the index there is nothing to warn of.
    let whole = run(&directory, &["--regions", "scattered.bed", "--no-index"]);
    assert_eq!(whole, fresh.apart_from_the_index());
}

/// An index that cannot be read, or that cannot be the index of this file,
/// is not used: the run says so and reads the whole file.
#[test]
fn an_index_that_cannot_be_used_is_left_aside() {
    let directory = scratch("unusable");
    put(&directory, &BEDS);
    for (input, index, as_name, choice, says) in [
        // Not an index at all.
        (
            "reads.bam",
            "edges.bed",
            "reads.bai",
            "scattered.bed",
            "warning: the index reads.bai cannot be read: ",
        ),
        (
            "reads.bam",
            "edges.bed",
            "reads.csi",
            "scattered.bed",
            "warning: the index reads.csi cannot be read: ",
        ),
        (
            "reads.cram",
            "reads.bam",
            "reads.crai",
            "scattered.bed",
            "warning: the index reads.crai cannot be read: ",
        ),
        // The index of a file with another number of reference sequences.
        (
            "reads.bam",
            "one_sequence.bai",
            "reads.bai",
            "scattered.bed",
            "warning: the index reads.bai is that of a file with 1 reference sequence, and \
             the input has 4. ",
        ),
        (
            "../cram/basic.no_ref.cram",
            "reads.cram.crai",
            "reads.crai",
            "one.bed",
            "warning: the index reads.crai names reference sequence 2, and the input has 1. ",
        ),
    ] {
        let here = directory.join(format!("{}.{as_name}", input.replace('/', ".")));
        put(&here, &[(input, "reads"), (index, as_name)]);
        put(&here, &BEDS);
        fs::write(here.join("one.bed"), "ref1\t0\t400\n").expect("a BED file");
        let outcome = run(&here, &["--regions", choice]);
        let whole = run(&here, &["--regions", choice, "--no-index"]);
        let what = format!("{input} with {index} as {as_name}");
        assert_eq!(outcome.code, Some(0), "{what}: {}", outcome.stderr);
        assert!(
            outcome.stderr.starts_with(says),
            "{what}: {}",
            outcome.stderr
        );
        let warning = outcome.stderr.lines().next().expect("a line");
        assert!(
            warning.ends_with(". The whole input is read"),
            "{what}: {warning}"
        );
        assert_eq!(outcome.index(), None, "{what}");
        assert_eq!(outcome.files, whole.files, "{what}");
        assert_eq!(
            outcome.stderr.lines().skip(1).collect::<Vec<_>>(),
            whole.stderr.lines().collect::<Vec<_>>(),
            "{what}"
        );
    }
}

/// The index of another file with the same reference sequences cannot be
/// told from the right one before the reading goes wrong, if it does. The
/// error then says that the input was read by an index and how to do without
/// it.
#[test]
fn an_error_under_an_index_names_the_index() {
    let directory = scratch("wrong");
    for (input, index, as_name, choice) in [
        // The containers of the one file are not where those of the other are.
        (
            "reads.cram",
            "reads.slices.cram.crai",
            "reads.crai",
            &["--regions", "scattered.bed"][..],
        ),
        // Nor are the blocks.
        (
            "reads.bam",
            "reads.blocks.bam.bai",
            "reads.bai",
            &["--references", "chrB"],
        ),
    ] {
        let here = directory.join(input);
        put(&here, &[(input, "reads"), (index, as_name)]);
        put(&here, &BEDS);
        run(&here, choice).is_error(
            2,
            &[
                "error: reads: ",
                &format!(
                    ". Only the parts of the input that its index {as_name} names were read, \
                     and records are numbered as they were read; --no-index reads the whole input"
                ),
            ],
            input,
        );
        let whole = run(&here, &[choice, &["--no-index"][..]].concat());
        assert_eq!(whole.code, Some(0), "{input}: {}", whole.stderr);
    }
}
