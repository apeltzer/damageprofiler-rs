//! `--library` and `--treatment` of `profile`: which counts show the damage of
//! a kind of library.
//!
//! PMDtools 0.60 counts the damage of double-stranded libraries without UDG,
//! with UDG-half and with full UDG in its `--deamination` table, and the
//! `C>T` at the 3' end that a single-stranded library shows in its
//! `--platypus` table. Its tables of `tests/fixtures/library.sam`, recorded
//! from the pinned container under `tests/golden/pmdtools/library-*`, are
//! what the summary file has to hold, to the five and four decimals that
//! PMDtools writes. On this fixture the conventions of the two tools agree:
//! its reads have no clips and no insertions or deletions, and none of
//! PMDtools' slips reaches the 30 positions of its tables (see
//! `tests/fixtures/make_library.py`).
//!
//! PMDtools has no table of a single-stranded library treated with UDG; those
//! numbers are checked against `counts.tsv` of the same run. Where PMDtools
//! takes a context from elsewhere than the reference (D-27, D-28),
//! `tests/fixtures/library_slips.sam` shows it.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Output;

use assert_cmd::Command;
use serde_json::Value;

/// The positions of PMDtools' tables, 30 unless told otherwise.
const POSITIONS: usize = 30;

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

/// The output of one run.
struct Run {
    output: Output,
    directory: PathBuf,
}

impl Run {
    fn stderr(&self) -> String {
        String::from_utf8_lossy(&self.output.stderr).into_owned()
    }

    fn bytes(&self, name: &str) -> Vec<u8> {
        fs::read(self.directory.join(name)).unwrap_or_else(|error| {
            panic!("{name}: {error}\n{}", self.stderr());
        })
    }

    fn json(&self) -> Value {
        serde_json::from_slice(&self.bytes("damageprofiler-rs.json")).expect("valid JSON")
    }

    /// The frequencies of the damage at `end` of the stratum at `index`, with
    /// the substitution they are of.
    fn deamination(&self, index: usize, end: &str) -> (String, Vec<Option<f64>>) {
        let json = self.json();
        let at = &json["strata"][index]["deamination"][end];
        let substitution = at["substitution"].as_str().expect("a substitution");
        let frequencies = at["frequencies"]
            .as_array()
            .expect("a list")
            .iter()
            .map(Value::as_f64)
            .collect();
        (substitution.to_owned(), frequencies)
    }
}

/// Runs `profile` on `library.sam` with `more`, in a directory of its own.
fn profile(test: &str, more: &[&str]) -> Run {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("library")
        .join(test);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old output removed");
    }
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .arg("profile")
        .arg("-i")
        .arg(fixture("library.sam"))
        .arg("-o")
        .arg(&directory)
        .args(["--window", "30"])
        .args(more)
        .output()
        .expect("the command runs");
    let run = Run { output, directory };
    assert!(run.output.status.success(), "{test}: {}", run.stderr());
    run
}

/// A column of a table that PMDtools wrote for a golden case, by its name in
/// the header, as numbers.
fn pmdtools(case: &str, file: &str, column: &str) -> Vec<f64> {
    let path = repository()
        .join("tests/golden/pmdtools")
        .join(case)
        .join("expected")
        .join(file);
    let text =
        fs::read_to_string(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()));
    let mut lines = text.lines();
    // The header of `--deamination` has a blank after its first tab.
    let header: Vec<&str> = lines
        .next()
        .expect("a header")
        .split('\t')
        .map(str::trim)
        .collect();
    let at = header
        .iter()
        .position(|name| *name == column)
        .unwrap_or_else(|| panic!("{case}: no column {column}"));
    lines
        .map(|line| {
            let field = line.split('\t').nth(at).expect("a field");
            field
                .parse()
                .unwrap_or_else(|_| panic!("{case}: not a number: {field}"))
        })
        .collect()
}

/// Our frequencies, rounded to the decimals PMDtools writes, are its numbers.
/// Python's `round` and Rust's formatting both round the exact value of the
/// double to the nearest decimal, so the two agree digit for digit.
fn same_as_pmdtools(what: &str, ours: &[Option<f64>], theirs: &[f64], decimals: usize) {
    assert_eq!(theirs.len(), POSITIONS, "{what}");
    assert_eq!(ours.len(), POSITIONS, "{what}");
    for (position, (ours, theirs)) in ours.iter().zip(theirs).enumerate() {
        let ours = ours.unwrap_or_else(|| panic!("{what}: no frequency at {}", position + 1));
        let rounded: f64 = format!("{ours:.decimals$}").parse().expect("a number");
        assert_eq!(
            rounded,
            *theirs,
            "{what} at position {}: {ours} against {theirs}",
            position + 1
        );
    }
}

/// A double-stranded library, untreated, after UDG-half and after full UDG:
/// `C>T` at the 5' end and `G>A` at the 3' end are those of PMDtools'
/// `--deamination`, `--deamination --UDGhalf` and `--deamination --CpG`.
#[test]
fn double_stranded_libraries_are_counted_as_pmdtools_counts_them() {
    for (treatment, case) in [
        ("none", "library-deamination"),
        ("half", "library-deamination-udghalf"),
        ("full", "library-deamination-cpg"),
    ] {
        let run = profile(&format!("ds-{treatment}"), &["--treatment", treatment]);
        let json = run.json();
        assert_eq!(json["settings"]["library"], "ds");
        assert_eq!(json["settings"]["treatment"], treatment);
        let (five, ours) = run.deamination(0, "5p");
        assert_eq!(five, "C>T");
        same_as_pmdtools(
            &format!("{treatment} 5p"),
            &ours,
            &pmdtools(case, "deamination.txt", "CT"),
            5,
        );
        let (three, ours) = run.deamination(0, "3p");
        assert_eq!(three, "G>A");
        same_as_pmdtools(
            &format!("{treatment} 3p"),
            &ours,
            &pmdtools(case, "deamination.txt", "GA"),
            5,
        );
    }
    // `--ss` does not change PMDtools' table: it is that of a double-stranded
    // library, whose 3' end is G>A.
    let plain = pmdtools("library-deamination", "deamination.txt", "GA");
    let ss = pmdtools("library-deamination-ss", "deamination.txt", "GA");
    assert_eq!(plain, ss);
}

/// A single-stranded library without UDG: `C>T` at the 3' end is that of
/// PMDtools' `--platypus`, which counts every C from the 3' end in its
/// columns outside CpG context. The 5' end is that of any library.
#[test]
fn a_single_stranded_library_shows_c_to_t_at_the_three_prime_end() {
    let run = profile("ss-none", &["--library", "ss"]);
    let (three, ours) = run.deamination(0, "3p");
    assert_eq!(three, "C>T");
    same_as_pmdtools(
        "ss 3p",
        &ours,
        &pmdtools("library-platypus", "platypus.txt", "CT3"),
        4,
    );
    for column in ["CT_CpG_3", "CC_CpG_3"] {
        let cpg = pmdtools("library-platypus", "platypus.txt", column);
        assert!(cpg.iter().all(|&value| value == 0.0), "{column}");
    }
    let (five, ours) = run.deamination(0, "5p");
    assert_eq!(five, "C>T");
    same_as_pmdtools(
        "ss 5p",
        &ours,
        &pmdtools("library-deamination", "deamination.txt", "CT"),
        5,
    );
}

/// How often a reference C faced each read base at the 3' end, by position,
/// from `counts.tsv`: in CpG context, and in any.
fn cytosines_at_three_prime(run: &Run) -> BTreeMap<(u32, bool), (u64, u64)> {
    let text = String::from_utf8(run.bytes("counts.tsv")).expect("text");
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().expect("a header").split('\t').collect();
    let column = |name: &str| header.iter().position(|&h| h == name).expect(name);
    let [stratum, end, position, reference, read, context, count] = [
        "stratum",
        "end",
        "position",
        "reference",
        "read",
        "context",
        "count",
    ]
    .map(column);
    let mut sums: BTreeMap<(u32, bool), (u64, u64)> = BTreeMap::new();
    for line in lines {
        let fields: Vec<&str> = line.split('\t').collect();
        if fields[stratum] != "all"
            || fields[end] != "3p"
            || fields[reference] != "C"
            || !["A", "C", "G", "T"].contains(&fields[read])
        {
            continue;
        }
        let position: u32 = fields[position].parse().expect("a position");
        let count: u64 = fields[count].parse().expect("a count");
        let damaged = u64::from(fields[read] == "T");
        for cpg in [false, true] {
            if cpg && fields[context] != "CpG" {
                continue;
            }
            let sum = sums.entry((position, cpg)).or_default();
            sum.0 += count;
            sum.1 += count * damaged;
        }
    }
    sums
}

/// A single-stranded library after UDG: `C>T` at the 3' end, of the Cs in
/// CpG context, and at the last base of every C after UDG-half. With the
/// reference, the context of the last base is known; without, a read with an
/// MD tag does not say it, and full treatment then has no number there.
#[test]
fn a_single_stranded_library_after_udg_counts_the_cytosines_that_keep_their_damage() {
    let reference = ["-r", &fixture("library.fa")];
    for treatment in ["half", "full"] {
        let mut args = vec!["--library", "ss", "--treatment", treatment];
        args.extend(reference);
        let run = profile(&format!("ss-{treatment}"), &args);
        let sums = cytosines_at_three_prime(&run);
        let (three, ours) = run.deamination(0, "3p");
        assert_eq!(three, "C>T");
        for (index, ours) in ours.iter().enumerate() {
            let position = index as u32 + 1;
            let cpg = treatment == "full" || position > 1;
            let (covered, damaged) = sums[&(position, cpg)];
            assert!(covered > 0, "{treatment} {position}");
            assert_eq!(
                *ours,
                Some(damaged as f64 / covered as f64),
                "{treatment} {position}"
            );
        }
        // The 5' end is that of a double-stranded library after the same
        // treatment, which PMDtools counted.
        let case = if treatment == "half" {
            "library-deamination-udghalf"
        } else {
            "library-deamination-cpg"
        };
        same_as_pmdtools(
            &format!("ss {treatment} 5p"),
            &run.deamination(0, "5p").1,
            &pmdtools(case, "deamination.txt", "CT"),
            5,
        );
    }

    // Without a reference, the last C of a read with an MD tag is of unknown
    // context. With one, it is known also without the bases next to the reads.
    let run = profile(
        "ss-full-unknown",
        &["--library", "ss", "--treatment", "full"],
    );
    let (_, ours) = run.deamination(0, "3p");
    assert_eq!(ours[0], None);
    assert!(ours[1..].iter().all(Option::is_some));
    let run = profile(
        "ss-full-around-0",
        &[
            "--library",
            "ss",
            "--treatment",
            "full",
            "-r",
            &fixture("library.fa"),
            "--around",
            "0",
        ],
    );
    let (_, ours) = run.deamination(0, "3p");
    assert!(ours.iter().all(Option::is_some));
}

/// The kind of library changes the damage it shows, in the summary file and
/// the report, and nothing that is counted: the tables and the plots are the
/// same, and so is the summary file but for the settings and the damage.
#[test]
fn the_kind_of_library_changes_no_table() {
    let reference = ["-r".to_owned(), fixture("library.fa")];
    let plain = profile(
        "plain",
        &[&reference[0], &reference[1], "--by", "reference"],
    );
    let other = profile(
        "other",
        &[
            &reference[0],
            &reference[1],
            "--by",
            "reference",
            "--library",
            "ss",
            "--treatment",
            "half",
        ],
    );
    for file in [
        "strata.tsv",
        "counts.tsv",
        "frequencies.tsv",
        "lengths.tsv",
        "edit_distance.tsv",
        "composition.tsv",
        "plots/damage.svg",
        "plots/lengths.svg",
        "plots/edit_distance.svg",
    ] {
        assert!(plain.bytes(file) == other.bytes(file), "{file}");
    }
    let without = |run: &Run| {
        let mut json = run.json();
        let settings = json["settings"].as_object_mut().expect("settings");
        settings.remove("library");
        settings.remove("treatment");
        for stratum in json["strata"].as_array_mut().expect("strata") {
            stratum
                .as_object_mut()
                .expect("a stratum")
                .remove("deamination");
        }
        json
    };
    assert_eq!(without(&plain), without(&other));
    // The group of the one reference sequence has the numbers of all reads.
    assert_eq!(other.deamination(1, "3p"), other.deamination(0, "3p"));
    assert_ne!(plain.deamination(0, "3p"), other.deamination(0, "3p"));
    // At the 5' end UDG-half keeps the first base in any context, so only
    // that one is the same.
    let (plain_five, other_five) = (plain.deamination(0, "5p"), other.deamination(0, "5p"));
    assert_eq!(plain_five.0, other_five.0);
    assert_eq!(plain_five.1[0], other_five.1[0]);
    assert_ne!(plain_five.1[1..], other_five.1[1..]);
}

/// The report names the damage it shows, and the settings that chose it.
#[test]
fn the_report_shows_the_damage_of_the_library() {
    let plain = profile("report-plain", &[]);
    let report = String::from_utf8(plain.bytes("report.html")).expect("text");
    assert!(report.contains("C&gt;T, first base at the 5′ end"));
    assert!(report.contains("G&gt;A, last base at the 3′ end"));
    assert!(!report.contains("Treated with UDG"));
    assert!(!report.contains("single-stranded"));

    let run = profile(
        "report-ss-full",
        &[
            "-r",
            &fixture("library.fa"),
            "--library",
            "ss",
            "--treatment",
            "full",
        ],
    );
    let report = String::from_utf8(run.bytes("report.html")).expect("text");
    let (_, five) = run.deamination(0, "5p");
    let (_, three) = run.deamination(0, "3p");
    let tile = |label: &str, value: Option<f64>| {
        format!(
            "<p class=\"label\">{label}</p><p class=\"value\">{:.3}</p>",
            value.expect("a frequency")
        )
    };
    assert!(
        report.contains(&tile("C&gt;T in CpG, first base at the 5′ end", five[0])),
        "{report}"
    );
    assert!(report.contains(&tile("C&gt;T in CpG, last base at the 3′ end", three[0])));
    assert!(report.contains("<th scope=\"col\">C&gt;T in CpG from the 3′ end</th>"));
    assert!(report.contains("single-stranded: damage shows as C&gt;T at both ends"));
    assert!(report.contains("full: damage counted in CpG context only"));

    // After UDG-half the first base counts in any context.
    let run = profile("report-half", &["--treatment", "half"]);
    let report = String::from_utf8(run.bytes("report.html")).expect("text");
    assert!(report.contains("C&gt;T, first base at the 5′ end"));
    assert!(
        report
            .contains("<th scope=\"col\">C&gt;T in CpG beyond the first base from the 5′ end</th>")
    );
}

/// `counts.tsv` of all reads, by end, position, reference base, read base
/// and context.
fn counts(run: &Run) -> BTreeMap<(String, u32, String, String, String), u64> {
    let text = String::from_utf8(run.bytes("counts.tsv")).expect("text");
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().expect("a header").split('\t').collect();
    let column = |name: &str| header.iter().position(|&h| h == name).expect(name);
    let [stratum, end, position, reference, read, context, count] = [
        "stratum",
        "end",
        "position",
        "reference",
        "read",
        "context",
        "count",
    ]
    .map(column);
    let mut counts = BTreeMap::new();
    for line in lines {
        let fields: Vec<&str> = line.split('\t').collect();
        if fields[stratum] != "all" {
            continue;
        }
        let key = (
            fields[end].to_owned(),
            fields[position].parse().expect("a position"),
            fields[reference].to_owned(),
            fields[read].to_owned(),
            fields[context].to_owned(),
        );
        *counts.entry(key).or_default() += fields[count].parse::<u64>().expect("a count");
    }
    counts
}

/// D-27 and D-28: where PMDtools takes the context of a base from elsewhere
/// than the reference, `profile` takes it from the reference. The rows of
/// PMDtools' tables are those of the recorded cases; row `z` is position
/// `z + 1`.
#[test]
fn the_context_comes_from_the_reference_where_pmdtools_takes_it_from_elsewhere() {
    let cpg = |column| pmdtools("library-slips-cpg", "deamination.txt", column);
    let half = |column| pmdtools("library-slips-udghalf", "deamination.txt", column);

    // D-27: `slip_read` has a C in CpG context at index 3 whose G is read as A.
    // `--CpG` looks at the read and leaves the C out; `--UDGhalf` looks at the
    // reference and counts it.
    for column in ["CT", "CA", "CG", "CC"] {
        assert_eq!(cpg(column)[3], 0.0, "{column}");
    }
    assert_eq!(half("CC")[3], 1.0);
    // D-28: `slip_wrap` begins with a G after a T of the reference and ends in
    // C. Both take the base before the G from the end of the read and count
    // the G at row 19 from the 3' end; neither counts the last C, at row 19
    // from the 5' end, though a G of the reference follows it.
    for table in [cpg, half] {
        assert_eq!(table("GG")[19], 1.0);
        for column in ["CT", "CA", "CG", "CC"] {
            assert_eq!(table(column)[19], 0.0, "{column}");
        }
    }

    let input = fixture("library_slips.sam");
    let reference = fixture("library.fa");
    let run = |test: &str, more: &[&str]| {
        let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
            .join("library")
            .join(test);
        if directory.exists() {
            fs::remove_dir_all(&directory).expect("old output removed");
        }
        let output = Command::cargo_bin("damageprofiler-rs")
            .expect("binary built")
            .args(["profile", "-i", &input, "--window", "30", "-o"])
            .arg(&directory)
            .args(more)
            .output()
            .expect("the command runs");
        let run = Run { output, directory };
        assert!(run.output.status.success(), "{test}: {}", run.stderr());
        run
    };
    let key = |end: &str, position, reference: &str, read: &str, context: &str| {
        (
            end.to_owned(),
            position,
            reference.to_owned(),
            read.to_owned(),
            context.to_owned(),
        )
    };
    let with = counts(&run("slips-reference", &["-r", &reference]));
    // The C of `slip_read` is in CpG context by the reference.
    assert_eq!(with.get(&key("5p", 4, "C", "C", "CpG")), Some(&1));
    // The first G of `slip_wrap` is not, and its last C is.
    assert_eq!(with.get(&key("3p", 20, "G", "G", "nonCpG")), Some(&1));
    assert_eq!(with.get(&key("5p", 20, "C", "C", "CpG")), Some(&1));
    // Without the reference, the bases next to the reads are not known.
    let without = counts(&run("slips-no-reference", &[]));
    assert_eq!(without.get(&key("5p", 4, "C", "C", "CpG")), Some(&1));
    assert_eq!(without.get(&key("3p", 20, "G", "G", "unknown")), Some(&1));
    assert_eq!(without.get(&key("5p", 20, "C", "C", "unknown")), Some(&1));
}

/// The options take their names only.
#[test]
fn other_kinds_are_an_error_on_the_command_line() {
    for (option, value) in [
        ("--library", "single"),
        ("--library", "DS"),
        ("--treatment", "partial"),
        ("--treatment", "udg"),
    ] {
        let output = Command::cargo_bin("damageprofiler-rs")
            .expect("binary built")
            .args(["profile", "-i", &fixture("library.sam"), "-o"])
            .arg(
                Path::new(env!("CARGO_TARGET_TMPDIR"))
                    .join("library")
                    .join("refused"),
            )
            .args([option, value])
            .output()
            .expect("the command runs");
        assert_eq!(output.status.code(), Some(1), "{option} {value}");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(stderr.contains("invalid value"), "{stderr}");
    }
}
