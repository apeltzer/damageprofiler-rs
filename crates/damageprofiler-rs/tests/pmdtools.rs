//! `profile --emit pmdtools-0.60` against the files of PMDtools 0.60.
//!
//! What PMDtools writes comes from the cases in `tests/golden/pmdtools`,
//! recorded from the pinned container. Where its rules and this tool's agree,
//! the files are the same byte for byte. Where they do not, `docs/deviations.md`
//! names the difference, and the tests below show it: against a recording of
//! PMDtools on an input where the difference cannot arise and the numbers have
//! to be the same, or by the rows that differ and nothing else.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use assert_cmd::Command;
use damageprofiler_core::python_format::repr;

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

/// The output of a run of `profile --emit pmdtools-0.60`.
struct Run {
    directory: PathBuf,
    stderr: String,
}

impl Run {
    fn file(&self, name: &str) -> String {
        fs::read_to_string(self.directory.join("compat/pmdtools").join(name))
            .unwrap_or_else(|error| panic!("{name}: {error}\n{}", self.stderr))
    }

    /// The table of `--deamination`, or of `--platypus`.
    fn table(&self, platypus: bool) -> String {
        self.file(if platypus {
            "platypus.txt"
        } else {
            "deamination.txt"
        })
    }

    /// The counts of `counts.tsv` by end, position, reference, read and context.
    fn counts(&self) -> BTreeMap<[String; 5], u64> {
        let text = fs::read_to_string(self.directory.join("counts.tsv")).expect("counts.tsv");
        let mut lines = text.lines();
        let header: Vec<&str> = lines.next().expect("a header").split('\t').collect();
        let column = |name: &str| header.iter().position(|h| *h == name).expect(name);
        let keys = ["end", "position", "reference", "read", "context"].map(column);
        let count = column("count");
        let mut counts = BTreeMap::new();
        for line in lines {
            let fields: Vec<&str> = line.split('\t').collect();
            let key = keys.map(|k| fields[k].to_owned());
            *counts.entry(key).or_default() += fields[count].parse::<u64>().expect("a count");
        }
        counts
    }
}

fn profile(test: &str, input: &str, more: &[&str]) -> Run {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("pmdtools")
        .join(test);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old output removed");
    }
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .args(["profile", "-i", &fixture(input), "-o"])
        .arg(&directory)
        .args(["--emit", "pmdtools-0.60", "--no-plots", "--no-report"])
        .args(more)
        .output()
        .expect("the command runs");
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(output.status.success(), "{test}: {stderr}");
    Run { directory, stderr }
}

/// What PMDtools wrote in a golden case.
fn pmdtools(case: &str, file: &str) -> String {
    let path = repository()
        .join("tests/golden/pmdtools")
        .join(case)
        .join("expected")
        .join(file);
    fs::read_to_string(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()))
}

/// The modes of `--deamination` by treatment: the name of `--treatment` and
/// the end of the name of the golden case.
const MODES: [(&str, &str); 3] = [
    ("none", "deamination"),
    ("half", "udghalf"),
    ("full", "cpg"),
];

/// Runs every treatment on `input` and compares both tables with the cases
/// `<prefix>-deamination`, `-udghalf`, `-cpg` and `-platypus`, for the
/// treatments in `treatments`.
fn same_as_pmdtools(test: &str, input: &str, more: &[&str], prefix: &str, treatments: &[&str]) {
    for (treatment, suffix) in MODES {
        if !treatments.contains(&treatment) {
            continue;
        }
        let mut args = vec!["--treatment", treatment];
        args.extend(more);
        let run = profile(&format!("{test}-{treatment}"), input, &args);
        assert_eq!(
            run.table(false),
            pmdtools(&format!("{prefix}-{suffix}"), "deamination.txt"),
            "{test}, {treatment}"
        );
        if treatment == "none" {
            assert_eq!(
                run.table(true),
                pmdtools(&format!("{prefix}-platypus"), "platypus.txt"),
                "{test}, platypus"
            );
        }
    }
}

/// The rows (positions) in which two tables differ.
fn rows_that_differ(ours: &str, theirs: &str) -> Vec<usize> {
    let ours: Vec<&str> = ours.lines().collect();
    let theirs: Vec<&str> = theirs.lines().collect();
    assert_eq!(ours[0], theirs[0], "the same header");
    assert_eq!(ours.len(), theirs.len());
    (1..ours.len())
        .filter(|&row| ours[row] != theirs[row])
        .map(|row| row - 1)
        .collect()
}

/// The value of a column in a row of a table.
fn cell(table: &str, position: usize, column: &str) -> String {
    let mut lines = table.lines();
    let header: Vec<&str> = lines.next().expect("a header").split('\t').collect();
    let at = header
        .iter()
        .position(|h| h.trim() == column)
        .unwrap_or_else(|| panic!("no column {column}"));
    let row = lines.nth(position).expect("the row");
    row.split('\t').nth(at).expect("the cell").to_owned()
}

#[test]
fn where_the_rules_agree_the_files_are_those_of_pmdtools() {
    let all = ["none", "half", "full"];
    // 60 reads of the basic fixture, PMDtools without a mode.
    let basic = profile("basic", "basic.sam", &[]);
    assert_eq!(
        basic.table(false),
        pmdtools("deamination", "deamination.txt")
    );
    assert_eq!(basic.table(true), pmdtools("platypus", "platypus.txt"));
    // 1,000 reads with damage by context and end.
    let reference = fixture("library.fa");
    for (treatment, case) in [
        ("none", "library-deamination"),
        ("half", "library-deamination-udghalf"),
        ("full", "library-deamination-cpg"),
    ] {
        let run = profile(
            &format!("library-{treatment}"),
            "library.sam",
            &["-r", &reference, "--treatment", treatment],
        );
        assert_eq!(
            run.table(false),
            pmdtools(case, "deamination.txt"),
            "{treatment}"
        );
        if treatment == "none" {
            assert_eq!(
                run.table(true),
                pmdtools("library-platypus", "platypus.txt")
            );
        }
    }
    // Matches and deletions on both strands, without and with a reference.
    same_as_pmdtools(
        "plain",
        "pmdtools_edges_plain.sam",
        &[],
        "edges-plain",
        &all,
    );
    same_as_pmdtools(
        "plain-reference",
        "pmdtools_edges_plain.sam",
        &["-r", &fixture("pmdtools_edges.fa")],
        "edges-plain",
        &all,
    );
    // A single-stranded library changes neither PMDtools' table nor this one.
    let single = profile(
        "library-ss",
        "library.sam",
        &["-r", &reference, "--library", "ss"],
    );
    assert_eq!(
        single.table(false),
        pmdtools("library-deamination-ss", "deamination.txt")
    );
    assert_eq!(
        pmdtools("library-deamination-ss", "deamination.txt"),
        pmdtools("library-deamination", "deamination.txt")
    );
    // The same with threads, which merge their counts.
    let threaded = profile(
        "library-threads",
        "library.sam",
        &["-r", &reference, "--threads", "3", "--treatment", "half"],
    );
    assert_eq!(
        threaded.table(false),
        pmdtools("library-deamination-udghalf", "deamination.txt")
    );
}

/// D-33. PMDtools counts every read with an `MD` tag whatever its flags say;
/// the files of `profile` have the reads that `profile` counts.
#[test]
fn the_reads_are_those_that_profile_counts() {
    let all = ["none", "half", "full"];
    same_as_pmdtools(
        "flags",
        "pmdtools_edges_flags.sam",
        &[],
        "edges-flags-kept",
        &all,
    );
    // Without the filters of flags, the reads are PMDtools' reads.
    same_as_pmdtools(
        "flags-all",
        "pmdtools_edges_flags.sam",
        &["--exclude-flags", "0"],
        "edges-flags",
        &["none", "half"],
    );
    // With full UDG, PMDtools takes the base after a C from the read; one
    // read shows its CpG G as A at the 3' end (D-27).
    let full = profile(
        "flags-all-full",
        "pmdtools_edges_flags.sam",
        &["--exclude-flags", "0", "--treatment", "full"],
    );
    let theirs = pmdtools("edges-flags-cpg", "deamination.txt");
    assert_eq!(rows_that_differ(&full.table(false), &theirs), [28]);
    assert_eq!(cell(&full.table(false), 28, "CC"), "1.0");
    assert_eq!(cell(&theirs, 28, "CC"), "0.00000");
}

/// D-31. PMDtools leaves out reads without an `MD` tag; with a reference,
/// this tool counts them. Both leave out reads with hard clips, padding or
/// skipped regions, and reads without base qualities.
#[test]
fn reads_without_md_tags_are_counted_with_a_reference() {
    let reference = fixture("pmdtools_edges.fa");
    let run = profile(
        "left-out",
        "pmdtools_edges_left_out.sam",
        &["-r", &reference],
    );
    assert!(
        run.stderr
            .contains("4 left out of them, as PMDtools leaves them out"),
        "{}",
        run.stderr
    );
    assert_eq!(
        run.table(false),
        pmdtools("edges-left-out-with-md-deamination", "deamination.txt")
    );
    assert_ne!(
        run.table(false),
        pmdtools("edges-left-out-deamination", "deamination.txt")
    );
    // PMDtools counted nothing of that file.
    let theirs = pmdtools("edges-left-out-deamination", "deamination.txt");
    assert!(theirs.lines().skip(1).all(|row| {
        row.split('\t')
            .skip(1)
            .all(|v| v.is_empty() || v == "0.00000")
    }));
}

/// D-32. PMDtools' reverse complement drops a base other than `A`, `C`,
/// `G`, `T`, `N`, `Y` and `R`, so that the bases after it move one position
/// on; here every base keeps its position, and one that is not `A`, `C`,
/// `G` or `T` counts as an `N` does: not at all.
#[test]
fn a_base_of_another_letter_keeps_its_place() {
    same_as_pmdtools(
        "iupac",
        "pmdtools_edges_iupac.sam",
        &[],
        "edges-iupac-n",
        &["none", "half", "full"],
    );
    let run = profile("iupac-none", "pmdtools_edges_iupac.sam", &[]);
    assert_ne!(
        run.table(false),
        pmdtools("edges-iupac-deamination", "deamination.txt")
    );
}

/// D-29. For a read with a deletion and a soft clip or an insertion, PMDtools
/// pairs the read bases after the deletion with reference bases from as many
/// places before as were deleted. The damage that the fixture planted at the
/// 3' end shows here and is lost there.
#[test]
fn a_deletion_with_a_clip_keeps_its_reference() {
    let run = profile(
        "deletion-and-clip",
        "pmdtools_edges_deletion_and_clip.sam",
        &[],
    );
    let theirs = pmdtools("edges-deletion-and-clip-deamination", "deamination.txt");
    assert_eq!(
        rows_that_differ(&run.table(false), &theirs),
        [0, 2, 8, 9, 20, 21]
    );
    let platypus = run.table(true);
    let their_platypus = pmdtools("edges-deletion-and-clip-platypus", "platypus.txt");
    // The G>A two bases from the 3' end of clip_then_deletion, in CpG context.
    assert_eq!(cell(&platypus, 2, "GA_CpG_3"), "1.0");
    assert_eq!(cell(&their_platypus, 2, "GA_CpG_3"), "0");
    assert_eq!(cell(&their_platypus, 2, "AA3"), "1.0");
    // With a reference, which gives the same bases as the tags.
    let reference = profile(
        "deletion-and-clip-reference",
        "pmdtools_edges_deletion_and_clip.sam",
        &["-r", &fixture("pmdtools_edges.fa")],
    );
    assert_eq!(reference.table(false), run.table(false));
}

/// D-30. Next to an insertion or a deletion, the CpG context of a `C` or `G`
/// is that of the reference sequence; PMDtools takes the base next to it in
/// the reference it rebuilt, which is a gap after an insertion and the base
/// after a deletion. Without treatment, context does not matter.
#[test]
fn the_context_next_to_an_indel_is_that_of_the_reference() {
    let none = profile(
        "indel-context-none",
        "pmdtools_edges_indel_context.sam",
        &[],
    );
    assert_eq!(
        none.table(false),
        pmdtools("edges-indel-context-deamination", "deamination.txt")
    );
    for (treatment, suffix) in [("half", "udghalf"), ("full", "cpg")] {
        let run = profile(
            &format!("indel-context-{treatment}"),
            "pmdtools_edges_indel_context.sam",
            &["--treatment", treatment],
        );
        let ours = run.table(false);
        let theirs = pmdtools(&format!("edges-indel-context-{suffix}"), "deamination.txt");
        // The C before the deletion (5' position 1), the G after the deletion
        // of the reverse read (its molecule's C at position 10), and the G
        // after the insertion (3' position 29).
        assert_eq!(rows_that_differ(&ours, &theirs), [1, 10, 29], "{treatment}");
        assert_eq!(cell(&ours, 1, "CT"), "1.0");
        assert_eq!(cell(&ours, 10, "CC"), "1.0");
        assert_eq!(cell(&ours, 29, "GG"), "1.0");
    }
    // In the table of contexts, the same bases are counted under the other.
    let ours = none.table(true);
    let theirs = pmdtools("edges-indel-context-platypus", "platypus.txt");
    for (position, outside, inside) in [
        (1, "CT5", "CT_CpG_5"),
        (10, "CC5", "CC_CpG_5"),
        (29, "GG3", "GG_CpG_3"),
    ] {
        assert_eq!(cell(&theirs, position, outside), "1.0");
        assert_eq!(cell(&theirs, position, inside), "0");
        assert_eq!(cell(&ours, position, outside), "0");
        assert_eq!(cell(&ours, position, inside), "1.0");
    }
    assert_eq!(rows_that_differ(&ours, &theirs), [1, 10, 29]);
}

/// D-27 and D-28 in the files: the two reads of `library_slips.sam`.
#[test]
fn the_context_comes_from_the_reference_at_the_ends_of_a_read() {
    let reference = fixture("library.fa");
    for (treatment, case, rows) in [
        ("half", "library-slips-udghalf", &[19][..]),
        ("full", "library-slips-cpg", &[3, 19][..]),
    ] {
        let run = profile(
            &format!("slips-{treatment}"),
            "library_slips.sam",
            &["-r", &reference, "--treatment", treatment],
        );
        let ours = run.table(false);
        let theirs = pmdtools(case, "deamination.txt");
        assert_eq!(rows_that_differ(&ours, &theirs), rows, "{treatment}");
        // The last C of slip_wrap is followed by G in the reference; its
        // first G comes after a T there, not after its last base.
        assert_eq!(cell(&ours, 19, "CC"), "1.0");
        assert_eq!(cell(&ours, 19, "GG"), "0.00000");
        assert_eq!(cell(&theirs, 19, "GG"), "1.0");
    }
}

/// `first.txt` gives the C>T of the first base at the 5' end, as PMDtools'
/// `--first` says it does and fails to: of the reference C there under a C
/// or a T of the read, the share of T, and its standard error. After full
/// UDG only C in CpG context count.
#[test]
fn the_first_base_and_its_standard_error() {
    // The command of the packaged release fails.
    let theirs = pmdtools("first", "_stderr.txt");
    assert!(theirs.contains("NameError: name 'n' is not defined"));
    for (treatment, contexts) in [
        ("none", &["CpG", "nonCpG", "unknown"][..]),
        ("half", &["CpG", "nonCpG", "unknown"][..]),
        ("full", &["CpG"][..]),
    ] {
        let run = profile(
            &format!("first-{treatment}"),
            "library.sam",
            &["-r", &fixture("library.fa"), "--treatment", treatment],
        );
        let counts = run.counts();
        let at = |read: &str| -> u64 {
            contexts
                .iter()
                .map(|context| {
                    let key = ["5p", "1", "C", read, context].map(str::to_owned);
                    counts.get(&key).copied().unwrap_or(0)
                })
                .sum()
        };
        let (t, c) = (at("T"), at("C"));
        assert!(t > 0 && c > 0, "{treatment}");
        let n = (t + c) as f64;
        let f = t as f64 / n;
        let error = (f * (1.0 - f) / n).sqrt();
        assert_eq!(
            run.file("first.txt"),
            format!(
                "C>T_at_1st_position_and_SE: \t {} \t {}\n",
                repr(f),
                repr(error)
            ),
            "{treatment}"
        );
    }
    // Without a C at the first base, there is nothing to divide.
    let run = profile("first-none", "only_unmapped.sam", &[]);
    assert_eq!(
        run.file("first.txt"),
        "C>T_at_1st_position_and_SE: \t nan \t nan\n"
    );
}
