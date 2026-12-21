//! The read filters of `profile`: `--exclude-flags`, `--require-flags`,
//! `--min-mapq`, `--only-merged`, `--min-length`, `--max-length` and
//! `--min-baseq`.
//!
//! A filter that leaves reads out must give the tables of a run without it
//! on a copy of the input from which the test has taken those reads out
//! itself. Which reads go, and for which reason, the test decides from the
//! fields of the SAM text with code of its own.
//!
//! Single bases cannot be taken out of a copy that way, so `--min-baseq` is
//! held to what follows from the qualities in the input: with a window as
//! long as the longest read, every read base below the quality takes one
//! count out of `counts.tsv` and `composition.tsv`, the reference base under
//! it goes with it, and nothing else changes.

#[path = "../../damageprofiler-core/tests/common/many_reads.rs"]
mod many_reads;

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Output;

use assert_cmd::Command;
use serde_json::{Value, json};

/// The flags in the order in which `profile` checks them, with the names of
/// the summary file. A read with several excluded flags is counted under the
/// first.
const FLAGS: [(&str, u16); 12] = [
    ("unmapped", 0x4),
    ("secondary", 0x100),
    ("supplementary", 0x800),
    ("qc_fail", 0x200),
    ("duplicate", 0x400),
    ("paired", 0x1),
    ("proper_pair", 0x2),
    ("mate_unmapped", 0x8),
    ("reverse", 0x10),
    ("mate_reverse", 0x20),
    ("first", 0x40),
    ("last", 0x80),
];

/// The reasons after the flags, in their order.
const OTHER_REASONS: [&str; 5] = [
    "without_required_flags",
    "mapping_quality",
    "not_merged",
    "length",
    "no_base_qualities",
];

/// The flags that keep a read out unless `--exclude-flags` is given.
const DEFAULT_EXCLUDED: u16 = 0x4 | 0x100 | 0x200 | 0x400 | 0x800;

/// The tables, which a filter changes only by the reads it leaves out.
const TABLES: [&str; 6] = [
    "strata.tsv",
    "counts.tsv",
    "frequencies.tsv",
    "lengths.tsv",
    "edit_distance.tsv",
    "composition.tsv",
];

/// A xorshift generator, for the changes made to the reads of
/// [`many_reads`].
struct Numbers(u64);

impl Numbers {
    fn below(&mut self, bound: u64) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0 % bound
    }
}

/// Reads of every kind the filters tell apart: the reads of
/// [`many_reads::records`] with flags of pairs, unmapped and supplementary
/// reads, mapping qualities from 0 to 60 and 255, the names that
/// AdapterRemoval gives merged reads and names that only look like them,
/// and base qualities from 2 to 41, or none.
fn reads() -> Vec<String> {
    let mut numbers = Numbers(0x2545_f491_4f6c_dd1d);
    many_reads::records(3000)
        .iter()
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let mut flag: u16 = fields[1].parse().expect("a flag");
            if numbers.below(2) == 0 {
                flag |= 0x1;
                if numbers.below(2) == 0 {
                    flag |= 0x2;
                }
                if numbers.below(8) == 0 {
                    flag |= 0x8;
                }
                if numbers.below(2) == 0 {
                    flag |= 0x20;
                }
                flag |= if numbers.below(2) == 0 { 0x40 } else { 0x80 };
            }
            match numbers.below(30) {
                0 => flag |= 0x4,
                1 => flag |= 0x800,
                _ => {}
            }
            let quality = [0, 5, 19, 20, 21, 30, 37, 60, 255][numbers.below(9) as usize];
            let name = fields[0];
            let name = match (name.strip_prefix("M_"), numbers.below(6)) {
                (Some(_), _) => name.to_owned(),
                (None, 0) => format!("MT_{name}"),
                (None, 1) => format!("MT{name}"),
                (None, 2) => format!("m_{name}"),
                (None, _) => name.to_owned(),
            };
            let length = fields[9].len();
            let qualities = if numbers.below(50) == 0 {
                "*".to_owned()
            } else {
                (0..length)
                    .map(|_| char::from(b'#' + numbers.below(40) as u8))
                    .collect()
            };
            let mut line = many_reads::with_field(line, 0, &name);
            line = many_reads::with_field(&line, 1, &flag.to_string());
            line = many_reads::with_field(&line, 4, &quality.to_string());
            many_reads::with_field(&line, 10, &qualities)
        })
        .collect()
}

/// The fields of a record line that the filters look at.
struct Read<'a> {
    name: &'a str,
    flag: u16,
    mapping_quality: u8,
    cigar: Vec<(u64, char)>,
    sequence: &'a str,
    qualities: &'a str,
}

impl<'a> Read<'a> {
    fn new(line: &'a str) -> Self {
        let fields: Vec<&str> = line.split('\t').collect();
        let mut cigar = Vec::new();
        let mut length = 0;
        for character in fields[5].chars() {
            match character.to_digit(10) {
                Some(digit) => length = length * 10 + u64::from(digit),
                None if fields[5] == "*" => {}
                None => {
                    cigar.push((length, character));
                    length = 0;
                }
            }
        }
        Self {
            name: fields[0],
            flag: fields[1].parse().expect("a flag"),
            mapping_quality: fields[4].parse().expect("a mapping quality"),
            cigar,
            sequence: fields[9],
            qualities: fields[10],
        }
    }

    /// The length of the molecule: the bases of the record and those
    /// clipped off it.
    fn length(&self) -> u64 {
        if self.cigar.is_empty() {
            return self.sequence.len() as u64;
        }
        self.cigar
            .iter()
            .filter(|(_, operation)| "MIS=XH".contains(*operation))
            .map(|(length, _)| length)
            .sum()
    }

    /// The bases below `quality` that are aligned to a base of the
    /// reference or inserted, which are those that `--min-baseq` takes out.
    fn bases_below(&self, quality: u8) -> u64 {
        let qualities = self.qualities.as_bytes();
        let mut at = 0;
        let mut below = 0;
        for &(length, operation) in &self.cigar {
            let length = length as usize;
            match operation {
                'M' | '=' | 'X' | 'I' => {
                    below += qualities[at..at + length]
                        .iter()
                        .filter(|&&character| character - b'!' < quality)
                        .count() as u64;
                    at += length;
                }
                'S' => at += length,
                _ => {}
            }
        }
        below
    }
}

/// A filter as the test understands it.
#[derive(Clone, Copy)]
struct Filter {
    excluded: u16,
    required: u16,
    min_mapping_quality: u8,
    only_merged: bool,
    min_length: Option<u64>,
    max_length: Option<u64>,
    min_base_quality: u8,
}

impl Filter {
    const DEFAULT: Self = Self {
        excluded: DEFAULT_EXCLUDED,
        required: 0,
        min_mapping_quality: 0,
        only_merged: false,
        min_length: None,
        max_length: None,
        min_base_quality: 0,
    };

    /// Why the read is left out: the first reason that applies.
    fn why(&self, read: &Read) -> Option<&'static str> {
        if let Some((name, _)) = FLAGS
            .iter()
            .find(|(_, bit)| read.flag & (self.excluded | 0x4) & bit != 0)
        {
            return Some(name);
        }
        if read.flag & self.required != self.required {
            return Some("without_required_flags");
        }
        if read.mapping_quality != 255 && read.mapping_quality < self.min_mapping_quality {
            return Some("mapping_quality");
        }
        if self.only_merged && !(read.name.starts_with("M_") || read.name.starts_with("MT_")) {
            return Some("not_merged");
        }
        let length = read.length();
        if self.min_length.is_some_and(|min| length < min)
            || self.max_length.is_some_and(|max| length > max)
        {
            return Some("length");
        }
        if self.min_base_quality > 0 && read.qualities == "*" {
            return Some("no_base_qualities");
        }
        None
    }

    /// The reads left out for each reason, as the summary file has them.
    fn left_out(&self, lines: &[String]) -> Value {
        let mut counts: BTreeMap<&str, u64> = FLAGS
            .iter()
            .map(|(name, _)| *name)
            .chain(OTHER_REASONS)
            .map(|name| (name, 0))
            .collect();
        for line in lines {
            if let Some(reason) = self.why(&Read::new(line)) {
                *counts.get_mut(reason).expect("a reason") += 1;
            }
        }
        json!(counts)
    }

    /// The lines of the reads that are counted.
    fn kept(&self, lines: &[String]) -> Vec<String> {
        lines
            .iter()
            .filter(|line| self.why(&Read::new(line)).is_none())
            .cloned()
            .collect()
    }
}

fn work(test: &str) -> PathBuf {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("filters")
        .join(test);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old output removed");
    }
    fs::create_dir_all(&directory).expect("directory made");
    directory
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
        fs::read_to_string(self.directory.join(name))
            .unwrap_or_else(|error| panic!("{name}: {error}\n{}", self.stderr()))
    }

    fn json(&self) -> Value {
        serde_json::from_str(&self.text("damageprofiler-rs.json")).expect("valid JSON")
    }

    /// The numbers of a table whose first `keys` columns say what is
    /// counted: by those columns and the name of the column of the number.
    fn cells(&self, name: &str, keys: usize) -> BTreeMap<String, u64> {
        let text = self.text(name);
        let mut lines = text.lines();
        let header: Vec<&str> = lines.next().expect("a header").split('\t').collect();
        let mut cells = BTreeMap::new();
        for line in lines {
            let fields: Vec<&str> = line.split('\t').collect();
            let key = fields[..keys].join("\t");
            for (column, value) in header[keys..].iter().zip(&fields[keys..]) {
                cells.insert(format!("{key}\t{column}"), value.parse().expect("a count"));
            }
        }
        cells
    }
}

/// Writes `lines` as SAM and runs `profile` on it. The reads get random
/// flags, those of pairs among them, without the template lengths of pairs:
/// they are counted each as a molecule of its own, with `--pairs reads`, so
/// that every read has the length the filters are checked against. The
/// length filter on fragments is checked in `tests/pairs.rs`.
fn profile(directory: &Path, name: &str, lines: &[String], options: &[&str]) -> Run {
    profile_of(directory, name, name, lines, options)
}

/// As [`profile`], with the input written to `input`.sam, so that runs that
/// are to write the same bytes read the same file.
fn profile_of(
    directory: &Path,
    input: &str,
    name: &str,
    lines: &[String],
    options: &[&str],
) -> Run {
    let input = directory.join(format!("{input}.sam"));
    fs::write(&input, many_reads::sam(lines)).expect("the input is written");
    let output_directory = directory.join(name);
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .arg("profile")
        .arg("-i")
        .arg(&input)
        .arg("-o")
        .arg(&output_directory)
        .args(["--pairs", "reads"])
        .args(options)
        .output()
        .expect("the command runs");
    assert!(
        output.status.success(),
        "{name}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    Run {
        output,
        directory: output_directory,
    }
}

/// The same tables, and the same numbers in the summary file.
fn assert_same_tables(filtered: &Run, copy: &Run, case: &str) {
    for table in TABLES {
        assert!(
            filtered.text(table) == copy.text(table),
            "{case}: {table} differs"
        );
    }
    let (filtered, copy) = (filtered.json(), copy.json());
    assert_eq!(filtered["reads"]["used"], copy["reads"]["used"], "{case}");
    assert!(
        filtered["strata"] == copy["strata"],
        "{case}: strata differ"
    );
}

/// Each filter that leaves reads out counts what a run without it counts on
/// the reads that the test keeps, and says how many it left out for which
/// reason.
#[test]
fn a_filter_counts_what_is_left_of_the_input() {
    let directory = work("left");
    let lines = reads();
    // Every kind of read is there.
    for (name, bit) in FLAGS {
        assert!(
            lines.iter().any(|line| Read::new(line).flag & bit != 0),
            "no read is {name}"
        );
    }
    let cases: [(&str, &[&str], Filter); 10] = [
        ("default", &[], Filter::DEFAULT),
        (
            "only-unmapped",
            &["--exclude-flags", "0x4"],
            Filter {
                excluded: 0x4,
                ..Filter::DEFAULT
            },
        ),
        (
            "reverse-and-duplicates",
            &["--exclude-flags", "REVERSE,duplicate"],
            Filter {
                excluded: 0x10 | 0x400,
                ..Filter::DEFAULT
            },
        ),
        (
            "first-of-proper-pairs",
            &["--require-flags", "proper_pair,READ1"],
            Filter {
                required: 0x2 | 0x40,
                ..Filter::DEFAULT
            },
        ),
        (
            "mapping-quality",
            &["--min-mapq", "20"],
            Filter {
                min_mapping_quality: 20,
                ..Filter::DEFAULT
            },
        ),
        (
            "merged",
            &["--only-merged"],
            Filter {
                only_merged: true,
                ..Filter::DEFAULT
            },
        ),
        (
            "lengths",
            &["--min-length", "40", "--max-length", "170"],
            Filter {
                min_length: Some(40),
                max_length: Some(170),
                ..Filter::DEFAULT
            },
        ),
        (
            "long",
            &["--min-length", "150"],
            Filter {
                min_length: Some(150),
                ..Filter::DEFAULT
            },
        ),
        (
            "no-base-qualities",
            &["--min-baseq", "1"],
            Filter {
                min_base_quality: 1,
                ..Filter::DEFAULT
            },
        ),
        (
            "all",
            &[
                "--exclude-flags",
                "3844",
                "--require-flags",
                "0x1",
                "--min-mapq",
                "21",
                "--only-merged",
                "--min-length",
                "30",
                "--max-length",
                "300",
            ],
            Filter {
                excluded: 0xf04,
                required: 0x1,
                min_mapping_quality: 21,
                only_merged: true,
                min_length: Some(30),
                max_length: Some(300),
                min_base_quality: 0,
            },
        ),
    ];
    for (case, options, filter) in cases {
        let mut options = options.to_vec();
        options.extend(["--by", "reference"]);
        let filtered = profile(&directory, case, &lines, &options);
        let kept = filter.kept(&lines);
        assert!(
            kept.len() > 50 && kept.len() < lines.len(),
            "{case}: {} reads kept",
            kept.len()
        );
        // No read of the copy has a flag that the run on it leaves out.
        let copy = profile(
            &directory,
            &format!("{case}-copy"),
            &kept,
            &["--exclude-flags", "unmapped", "--by", "reference"],
        );
        assert_same_tables(&filtered, &copy, case);
        assert_eq!(
            filtered.json()["reads"]["filtered"],
            filter.left_out(&lines),
            "{case}"
        );
        assert_eq!(
            filtered.json()["reads"]["used"],
            json!(kept.len()),
            "{case}"
        );
    }
}

/// Bases below `--min-baseq` and the reference bases under them are not
/// counted; reads, lengths, edit distances and deletions are as before.
#[test]
fn bases_below_the_quality_are_not_counted() {
    let directory = work("bases");
    let lines: Vec<String> = reads()
        .into_iter()
        .filter(|line| Read::new(line).qualities != "*")
        .collect();
    // Longer than every read, so that every base has a place at the 5' end.
    let window = ["--window", "500"];
    let all = profile_of(&directory, "reads", "all", &lines, &window);
    let explicit = profile_of(
        &directory,
        "reads",
        "zero",
        &lines,
        &[&window[..], &["--min-baseq", "0"]].concat(),
    );
    for name in TABLES.into_iter().chain(["damageprofiler-rs.json"]) {
        assert!(
            all.text(name) == explicit.text(name),
            "--min-baseq 0 changes {name}"
        );
    }
    for quality in [2, 20, 41] {
        let masked = profile(
            &directory,
            &format!("q{quality}"),
            &lines,
            &[&window[..], &["--min-baseq", &quality.to_string()]].concat(),
        );
        for table in ["strata.tsv", "lengths.tsv", "edit_distance.tsv"] {
            assert!(
                masked.text(table) == all.text(table),
                "Q{quality}: {table} differs"
            );
        }
        let below: u64 = Filter::DEFAULT
            .kept(&lines)
            .iter()
            .map(|line| Read::new(line).bases_below(quality))
            .sum();
        if quality == 2 {
            assert_eq!(below, 0);
        } else {
            assert!(below > 1000, "Q{quality}: {below} bases below");
        }
        // The columns that say what is counted: stratum, end, strand and
        // position, and in counts.tsv the reference, read and context.
        for (table, keys) in [("counts.tsv", 7), ("composition.tsv", 4)] {
            let (before, after) = (all.cells(table, keys), masked.cells(table, keys));
            // No row that was not there before, as a read base N in place of
            // one below the quality would make, and no number larger.
            for (cell, count) in &after {
                assert!(
                    before.get(cell).is_some_and(|before| count <= before),
                    "Q{quality}: {table} {cell} {count}"
                );
            }
            // Every base is at some position from the 5' end.
            let at_5p = |cells: &BTreeMap<String, u64>| -> u64 {
                cells
                    .iter()
                    .filter(|(cell, _)| cell.starts_with("all\t5p\t"))
                    .map(|(_, count)| count)
                    .sum()
            };
            assert_eq!(at_5p(&before) - at_5p(&after), below, "Q{quality}: {table}");
        }
        // A deletion has no read base, so no quality to fall below.
        let deletions = |run: &Run| -> BTreeMap<String, u64> {
            run.cells("counts.tsv", 7)
                .into_iter()
                .filter(|(cell, _)| cell.split('\t').nth(5) == Some("-"))
                .collect()
        };
        assert!(!deletions(&all).is_empty());
        assert_eq!(deletions(&masked), deletions(&all), "Q{quality}");
    }
}

/// The settings and the reasons are in the summary file, on standard error
/// and in the report; a run without filters has the report it had before
/// there were any.
#[test]
fn the_filters_are_reported() {
    let directory = work("reported");
    let lines = reads();
    let plain = profile(&directory, "plain", &lines, &[]);
    let settings = &plain.json()["settings"];
    assert_eq!(
        settings["excluded_flags"],
        json!([
            "unmapped",
            "secondary",
            "supplementary",
            "qc_fail",
            "duplicate"
        ])
    );
    assert_eq!(settings["required_flags"], json!([]));
    assert_eq!(settings["min_mapping_quality"], 0);
    assert_eq!(settings["only_merged"], false);
    assert_eq!(settings["min_length"], Value::Null);
    assert_eq!(settings["max_length"], Value::Null);
    assert_eq!(settings["min_base_quality"], 0);
    let report = plain.text("report.html");
    for label in [
        "Left out: unmapped",
        "Left out: secondary alignments",
        "Left out: supplementary alignments",
        "Left out: failing quality checks",
        "Left out: duplicates",
    ] {
        assert!(report.contains(label), "{label}");
    }
    assert_eq!(report.matches("Left out: ").count(), 5);
    for setting in [
        "flags left out",
        "Lowest",
        "Only merged",
        "Lengths of the reads",
    ] {
        assert!(!report.contains(setting), "{setting}");
    }

    let filtered = profile(
        &directory,
        "filtered",
        &lines,
        &[
            "--exclude-flags",
            "unmapped,dup",
            "--require-flags",
            "paired",
            "--min-mapq",
            "30",
            "--only-merged",
            "--max-length",
            "100",
            "--min-baseq",
            "20",
        ],
    );
    let json = filtered.json();
    let settings = &json["settings"];
    assert_eq!(settings["excluded_flags"], json!(["unmapped", "duplicate"]));
    assert_eq!(settings["required_flags"], json!(["paired"]));
    assert_eq!(settings["min_mapping_quality"], 30);
    assert_eq!(settings["only_merged"], true);
    assert_eq!(settings["min_length"], Value::Null);
    assert_eq!(settings["max_length"], 100);
    assert_eq!(settings["min_base_quality"], 20);
    let left_out = &json["reads"]["filtered"];
    let stderr = filtered.stderr();
    for (reason, line) in [
        ("unmapped", "left out: unmapped"),
        ("duplicate", "left out: duplicate"),
        (
            "without_required_flags",
            "left out: without all of paired (--require-flags)",
        ),
        (
            "mapping_quality",
            "left out: mapping quality below 30 (--min-mapq)",
        ),
        ("not_merged", "left out: not merged (--only-merged)"),
        ("length", "left out: longer than 100 (--max-length)"),
        (
            "no_base_qualities",
            "left out: no base qualities (--min-baseq)",
        ),
    ] {
        let count = left_out[reason].as_u64().expect("a count");
        assert!(count > 0, "{reason}");
        assert!(
            stderr.contains(&format!("  {count} {line}\n")),
            "{reason}: {stderr}"
        );
    }
    let report = filtered.text("report.html");
    for row in [
        "<th scope=\"row\">Left out: unmapped</th>",
        "<th scope=\"row\">Left out: duplicates</th>",
        "<th scope=\"row\">Left out: without all of paired</th>",
        "<th scope=\"row\">Left out: mapping quality below 30</th>",
        "<th scope=\"row\">Left out: not merged</th>",
        "<th scope=\"row\">Left out: length other than 100 or less</th>",
        "<th scope=\"row\">Left out: no base qualities</th>",
        "<th scope=\"row\">Reads with one of these flags left out</th><td>unmapped, duplicate</td>",
        "<th scope=\"row\">Reads without all of these flags left out</th><td>paired</td>",
        "<th scope=\"row\">Lowest mapping quality</th><td>30</td>",
        "<th scope=\"row\">Only merged reads</th>",
        "<th scope=\"row\">Lengths of the reads</th><td>100 or less</td>",
        "<th scope=\"row\">Lowest base quality</th><td>20</td>",
    ] {
        assert!(report.contains(row), "{row}");
    }
    assert!(!report.contains("Left out: secondary"));
}

/// The output is the same for any number of threads.
#[test]
fn threads_leave_out_the_same_reads() {
    let directory = work("threads");
    let lines = reads();
    let options = [
        "--exclude-flags",
        "0xf00",
        "--min-mapq",
        "20",
        "--only-merged",
        "--min-length",
        "30",
        "--min-baseq",
        "15",
        "--by",
        "reference",
    ];
    let one = profile_of(
        &directory,
        "reads",
        "one",
        &lines,
        &[&options[..], &["--threads", "1"]].concat(),
    );
    let three = profile_of(
        &directory,
        "reads",
        "three",
        &lines,
        &[&options[..], &["--threads", "3"]].concat(),
    );
    for name in TABLES
        .into_iter()
        .chain(["damageprofiler-rs.json", "report.html"])
    {
        assert!(one.text(name) == three.text(name), "{name} differs");
    }
}

/// A filter that no read could pass is a usage error, and so is a set of
/// flags that is none.
#[test]
fn impossible_filters_are_usage_errors() {
    let directory = work("errors");
    let input = directory.join("reads.sam");
    fs::write(&input, many_reads::sam(&reads()[..20])).expect("the input is written");
    let output_directory = directory.join("out");
    for (options, message) in [
        (
            &["--require-flags", "unmapped"][..],
            "unmapped reads are never counted",
        ),
        (
            &["--require-flags", "secondary"],
            "--require-flags names secondary, which --exclude-flags leaves out: no read would be counted (without --exclude-flags, those are unmapped,secondary,supplementary,qc_fail,duplicate)",
        ),
        (
            &[
                "--exclude-flags",
                "unmapped,reverse",
                "--require-flags",
                "0x30",
            ],
            "--require-flags names reverse, which --exclude-flags leaves out",
        ),
        (
            &["--min-length", "50", "--max-length", "49"],
            "--min-length 50 is above --max-length 49",
        ),
        (&["--min-length", "0"], "--min-length"),
        (&["--min-baseq", "94"], "--min-baseq"),
        (&["--min-mapq", "high"], "--min-mapq"),
        (
            &["--exclude-flags", "merged"],
            "`merged` is not a set of flags",
        ),
        (
            &["--exclude-flags", "secondary,"],
            "`secondary,` is not a set of flags",
        ),
        (
            &["--exclude-flags", "0x1000"],
            "`0x1000` is not a set of flags",
        ),
        (&["--exclude-flags", "4096"], "`4096` is not a set of flags"),
        (&["--exclude-flags", "0404"], "`0404` is not a set of flags"),
        (&["--require-flags", "0xg"], "`0xg` is not a set of flags"),
    ] {
        let output = Command::cargo_bin("damageprofiler-rs")
            .expect("binary built")
            .arg("profile")
            .arg("-i")
            .arg(&input)
            .arg("-o")
            .arg(&output_directory)
            .args(options)
            .output()
            .expect("the command runs");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(1), "{options:?}: {stderr}");
        assert!(stderr.contains(message), "{options:?}: {stderr}");
        assert!(!output_directory.exists(), "{options:?}");
    }
    // Names and numbers say the same; an empty set leaves out no read but
    // the unmapped ones.
    let settings = |name: &str, options: &[&str]| {
        profile(&directory, name, &reads()[..200], options).json()["settings"].clone()
    };
    let names = settings(
        "names",
        &[
            "--exclude-flags",
            "secondary,QCFAIL",
            "--require-flags",
            "PAIRED",
        ],
    );
    let numbers = settings(
        "numbers",
        &["--exclude-flags", "0x304", "--require-flags", "1"],
    );
    assert_eq!(names, numbers);
    assert_eq!(
        names["excluded_flags"],
        json!(["unmapped", "secondary", "qc_fail"])
    );
    assert_eq!(names["required_flags"], json!(["paired"]));
    let empty = settings("empty", &["--exclude-flags", ""]);
    assert_eq!(empty["excluded_flags"], json!(["unmapped"]));
}
