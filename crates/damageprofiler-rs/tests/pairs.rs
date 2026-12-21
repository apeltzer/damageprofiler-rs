//! The reads of pairs that were not merged, counted as the two ends of their
//! fragments.
//!
//! `tests/fixtures/library_pairs.sam` holds each read of `library.sam`, a
//! whole molecule of 40 to 80 bases, as the pair of 35-base reads that
//! sequencing it from both ends gives: a proper pair with the length of the
//! molecule as its template length. Counted as fragments, the pairs have to
//! give at each position up to 35 from either end what the molecules give,
//! and the same lengths.

use std::fs;
use std::path::{Path, PathBuf};

use assert_cmd::Command;
use serde_json::Value;

fn repository() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

fn fixture(name: &str) -> String {
    repository()
        .join("tests/fixtures")
        .join(name)
        .to_string_lossy()
        .into_owned()
}

struct Run {
    directory: PathBuf,
}

impl Run {
    fn file(&self, name: &str) -> String {
        fs::read_to_string(self.directory.join(name))
            .unwrap_or_else(|error| panic!("{name}: {error}"))
    }

    fn json(&self) -> Value {
        serde_json::from_str(&self.file("damageprofiler-rs.json")).expect("JSON")
    }
}

fn profile(test: &str, input: &str, more: &[&str]) -> Run {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("pairs")
        .join(test);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old output removed");
    }
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .args(["profile", "--no-plots", "--no-report", "-i"])
        .arg(fixture(input))
        .arg("-o")
        .arg(&directory)
        .args(more)
        .output()
        .expect("the command runs");
    assert!(
        output.status.success(),
        "{test}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    Run { directory }
}

/// `reads`, `reads_forward` and `reads_reverse` of each row of `strata.tsv`,
/// by the name of the stratum.
fn strata_reads(run: &Run) -> Vec<(String, [u64; 3])> {
    let text = run.file("strata.tsv");
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().expect("a header").split('\t').collect();
    let column = |name: &str| {
        header
            .iter()
            .position(|&column| column == name)
            .unwrap_or_else(|| panic!("no column {name}"))
    };
    let columns = [
        column("reads"),
        column("reads_forward"),
        column("reads_reverse"),
    ];
    lines
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            (
                fields[0].to_owned(),
                columns.map(|index| fields[index].parse().expect("a number")),
            )
        })
        .collect()
}

/// The tables that the ends of the molecules and their lengths make.
const TABLES: [&str; 4] = [
    "counts.tsv",
    "frequencies.tsv",
    "composition.tsv",
    "lengths.tsv",
];

#[test]
fn pairs_give_the_tables_of_the_molecules_they_were_cut_from() {
    let reference = fixture("library.fa");
    for (case, options) in [
        ("tags", vec![]),
        (
            "reference",
            vec!["-r", &reference, "--window", "35", "--around", "10"],
        ),
        ("groups", vec!["--by", "reference", "--treatment", "half"]),
        ("threads", vec!["-@", "3"]),
    ] {
        let molecules = profile(&format!("{case}-molecules"), "library.sam", &options);
        let pairs = profile(&format!("{case}-pairs"), "library_pairs.sam", &options);
        for table in TABLES {
            assert!(
                molecules.file(table) == pairs.file(table),
                "{case}: {table} differs"
            );
        }
        // Both reads of a pair are on the strand of their fragment.
        let doubled: Vec<(String, [u64; 3])> = strata_reads(&molecules)
            .into_iter()
            .map(|(name, reads)| (name, reads.map(|count| 2 * count)))
            .collect();
        assert_eq!(strata_reads(&pairs), doubled, "{case}: strata.tsv");
        let (molecules, pairs) = (molecules.json(), pairs.json());
        assert_eq!(pairs["settings"]["pairs"], "fragments");
        assert_eq!(pairs["reads"]["used"], 2_000, "{case}");
        assert_eq!(pairs["reads"]["first_mates"], 1_000, "{case}");
        assert_eq!(pairs["reads"]["last_mates"], 1_000, "{case}");
        assert_eq!(molecules["reads"]["first_mates"], 0, "{case}");
        let strata = |json: &Value| json["strata"].as_array().expect("strata").clone();
        for (all, stratum) in strata(&molecules).iter().zip(&strata(&pairs)) {
            // Both reads of a pair are on the strand of their fragment.
            for key in ["reads", "reads_forward", "reads_reverse"] {
                assert_eq!(
                    stratum[key].as_u64(),
                    all[key].as_u64().map(|reads| 2 * reads),
                    "{case}: {key}"
                );
            }
            for key in [
                "damage",
                "deamination",
                "length",
                "lengths",
                "counts",
                "composition",
                "flanks",
            ] {
                assert_eq!(stratum[key], all[key], "{case}: {key}");
            }
        }
    }
}

#[test]
fn as_reads_each_read_of_a_pair_is_a_molecule() {
    let fragments = profile("fragments", "library_pairs.sam", &[]);
    let reads = profile("reads", "library_pairs.sam", &["--pairs", "reads"]);
    assert_eq!(reads.json()["settings"]["pairs"], "reads");
    assert_eq!(reads.json()["reads"]["first_mates"], 0);
    assert_eq!(reads.json()["reads"]["last_mates"], 0);
    assert_eq!(
        reads.file("lengths.tsv"),
        "stratum\tstrand\tlength\tcount\nall\t+\t35\t1000\nall\t-\t35\t1000\n"
    );
    assert_ne!(reads.file("counts.tsv"), fragments.file("counts.tsv"));
    // The alignments are the same, so are their edit distances.
    for table in ["edit_distance.tsv", "identity.tsv"] {
        assert_eq!(reads.file(table), fragments.file(table), "{table}");
    }
}

/// The length filters take the length of the fragment, which both reads of a
/// pair know from their template length, so they keep or leave out both.
#[test]
fn the_length_filters_take_the_length_of_the_fragment() {
    let options = ["--min-length", "50", "--max-length", "70"];
    let molecules = profile("length-molecules", "library.sam", &options);
    let pairs = profile("length-pairs", "library_pairs.sam", &options);
    for table in TABLES {
        assert!(
            molecules.file(table) == pairs.file(table),
            "{table} differs"
        );
    }
    let left_out = |run: &Run| run.json()["reads"]["filtered"]["length"].as_u64();
    let molecules_left_out = left_out(&molecules).expect("a count");
    assert!(molecules_left_out > 100, "{molecules_left_out}");
    assert_eq!(left_out(&pairs), Some(2 * molecules_left_out));
}

/// A read of a pair without a template length, or of one that is not proper,
/// gives its end of the fragment and no length; a length filter leaves it
/// out, because its fragment's length is not known.
#[test]
fn a_pair_without_a_length_gives_its_ends() {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("pairs")
        .join("inputs");
    fs::create_dir_all(&directory).expect("a folder");
    let text = fs::read_to_string(fixture("library_pairs.sam")).expect("the fixture");
    let mut changed = String::new();
    for (index, line) in text.lines().enumerate() {
        if line.starts_with('@') {
            changed.push_str(line);
        } else {
            let mut fields: Vec<String> = line.split('\t').map(str::to_owned).collect();
            if index % 2 == 0 {
                // Not a proper pair.
                let flags: u16 = fields[1].parse().expect("flags");
                fields[1] = (flags & !0x2).to_string();
            } else {
                fields[8] = "0".to_owned();
            }
            changed.push_str(&fields.join("\t"));
        }
        changed.push('\n');
    }
    let input = directory.join("no_lengths.sam");
    fs::write(&input, changed).expect("the input is written");
    let input = input.to_string_lossy().into_owned();
    let molecules = profile("no-lengths-molecules", "library.sam", &[]);
    let pairs = profile("no-lengths", &input, &[]);
    assert_eq!(
        pairs.file("lengths.tsv"),
        "stratum\tstrand\tlength\tcount\n"
    );
    for table in ["counts.tsv", "frequencies.tsv", "composition.tsv"] {
        assert!(
            molecules.file(table) == pairs.file(table),
            "{table} differs"
        );
    }
    let json = pairs.json();
    assert_eq!(json["strata"][0]["reads"], 2_000);
    assert!(json["strata"][0]["length"].is_null());
    let filtered = profile("no-lengths-filtered", &input, &["--min-length", "1"]);
    assert_eq!(filtered.json()["reads"]["filtered"]["length"], 2_000);
}

/// The report says how many reads of pairs were counted as the ends of
/// their fragments, or that each read was a molecule of its own.
#[test]
fn the_report_says_how_the_reads_of_pairs_were_counted() {
    let page = |test: &str, more: &[&str]| {
        let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
            .join("pairs")
            .join(test);
        if directory.exists() {
            fs::remove_dir_all(&directory).expect("old output removed");
        }
        let output = Command::cargo_bin("damageprofiler-rs")
            .expect("binary built")
            .args(["profile", "--no-plots", "-i"])
            .arg(fixture("library_pairs.sam"))
            .arg("-o")
            .arg(&directory)
            .args(more)
            .output()
            .expect("the command runs");
        assert!(
            output.status.success(),
            "{test}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        fs::read_to_string(directory.join("report.html")).expect("a report")
    };
    let row = |label: &str, value: &str| {
        format!("<tr><th scope=\"row\">{label}</th><td>{value}</td></tr>\n")
    };
    let first = row(
        "Of those, first reads of pairs, counted as the 5′ end of their fragment",
        "1,000",
    );
    let last = row(
        "Of those, last reads of pairs, counted as the 3′ end of their fragment",
        "1,000",
    );
    let setting = row(
        "Reads of pairs",
        "each counted as a molecule of its own, with both ends and its own length",
    );

    let fragments = page("report-fragments", &[]);
    assert!(fragments.contains(&first), "no first reads");
    assert!(fragments.contains(&last), "no last reads");
    assert!(!fragments.contains(&setting), "pairs as reads");

    // Of the reads on the reverse strand, 516 are first reads and 484 last.
    let reverse = page("report-reverse", &["--require-flags", "reverse"]);
    assert!(
        reverse.contains(&first.replace("1,000", "516")),
        "first reads on the reverse strand"
    );
    assert!(
        reverse.contains(&last.replace("1,000", "484")),
        "last reads on the reverse strand"
    );

    let reads = page("report-reads", &["--pairs", "reads"]);
    assert!(
        !reads.contains("reads of pairs, counted as"),
        "ends counted"
    );
    assert!(reads.contains(&setting), "no setting of the pairs");
}

/// A group of few reads is kept in a smaller form than one of many; its reads
/// of pairs are on the strand of their fragment too.
#[test]
fn a_small_group_has_the_reads_of_pairs_on_the_strand_of_their_fragment() {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("pairs")
        .join("inputs");
    fs::create_dir_all(&directory).expect("a folder");
    let few = |name: &str, names: &[String]| {
        let text = fs::read_to_string(fixture(name)).expect("the fixture");
        let kept: String = text
            .lines()
            .filter(|line| {
                line.starts_with('@')
                    || names
                        .iter()
                        .any(|name| line.split('\t').next() == Some(name))
            })
            .map(|line| format!("{line}\n"))
            .collect();
        let path = directory.join(format!("few_{name}"));
        fs::write(&path, kept).expect("the input is written");
        path.to_string_lossy().into_owned()
    };
    let text = fs::read_to_string(fixture("library.sam")).expect("the fixture");
    let names: Vec<String> = text
        .lines()
        .filter(|line| !line.starts_with('@'))
        .take(6)
        .map(|line| line.split('\t').next().expect("a name").to_owned())
        .collect();
    let options = ["--by", "reference"];
    let molecules = profile("few-molecules", &few("library.sam", &names), &options);
    let pairs = profile("few-pairs", &few("library_pairs.sam", &names), &options);
    let reads = strata_reads(&molecules);
    assert_eq!(reads.len(), 2, "all and one group");
    assert!(
        reads[1].1[1] > 0 && reads[1].1[2] > 0,
        "reads on both strands"
    );
    let doubled: Vec<(String, [u64; 3])> = reads
        .into_iter()
        .map(|(name, reads)| (name, reads.map(|count| 2 * count)))
        .collect();
    assert_eq!(strata_reads(&pairs), doubled);
    for table in TABLES {
        assert!(
            molecules.file(table) == pairs.file(table),
            "{table} differs"
        );
    }
}
