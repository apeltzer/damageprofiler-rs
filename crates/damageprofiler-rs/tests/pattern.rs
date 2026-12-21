//! The kind of library that the damage shows, against `--library` and
//! `--treatment`.
//!
//! The rules and cutoffs are those of the mode check of pmdshodh 0.4.2. The
//! golden cases `pmdshodh/kind-*` recorded its `damage` command on the
//! fixtures of `tests/fixtures/kinds`, one for each kind of library: the
//! calls, the rates and the numbers of sites in `mode_check` have to be those
//! of `strata[0].pattern`, bit for bit, apart from the background of reads
//! too short for it (`deviations.md`, D-36).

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

fn golden(case: &str) -> Value {
    let path = repository()
        .join("tests/golden/pmdshodh")
        .join(case)
        .join("expected/damage.json");
    let text = fs::read_to_string(&path).unwrap_or_else(|error| panic!("{case}: {error}"));
    serde_json::from_str(&text).expect("JSON")
}

struct Run {
    directory: PathBuf,
    stderr: String,
}

impl Run {
    fn json(&self) -> Value {
        let text = fs::read_to_string(self.directory.join("damageprofiler-rs.json"))
            .expect("the summary file");
        serde_json::from_str(&text).expect("JSON")
    }

    fn report(&self) -> String {
        fs::read_to_string(self.directory.join("report.html")).expect("the report")
    }
}

/// `profile` on a fixture with `more`; it has to succeed.
fn run(test: &str, input: &str, more: &[&str]) -> Run {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("pattern")
        .join(test);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old output removed");
    }
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .args(["profile", "--no-plots", "-i"])
        .arg(fixture(input))
        .arg("-o")
        .arg(&directory)
        .args(more)
        .output()
        .expect("the command runs");
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(output.status.success(), "{test}: {stderr}");
    Run { directory, stderr }
}

/// The golden cases `pmdshodh/kind-*`: the case, its fixture, and the kind
/// of library it was run with.
const KINDS: [(&str, &str, &str, &str); 9] = [
    ("kind-ds-none", "ds_none", "ds", "none"),
    ("kind-ds-half", "ds_half", "ds", "half"),
    ("kind-ds-full", "ds_full", "ds", "full"),
    ("kind-ss-none", "ss_none", "ss", "none"),
    ("kind-ss-half", "ss_half", "ss", "half"),
    ("kind-ss-none-short", "ss_none_short", "ss", "none"),
    ("kind-modern", "modern", "ds", "none"),
    ("kind-ss-none-as-ds", "ss_none", "ds", "none"),
    ("kind-ds-full-as-none", "ds_full", "ds", "none"),
];

/// What of `mode_check` of pmdshodh differs from `pattern` of this tool: the
/// calls, the agreements, the rates and the numbers of sites it writes.
fn differences(theirs: &Value, ours: &Value) -> Vec<&'static str> {
    let sites = &ours["sites"];
    let (library, treatment) = (&theirs["library"], &theirs["treatment"]);
    let count = |value: &Value| value.as_u64().expect("a count");
    let cpg_sites =
        count(&sites["3p_cpg_c_to_t"]["sites"]).min(count(&sites["3p_cpg_g_to_a"]["sites"]));
    let compared: [(&str, &Value, &Value); 17] = [
        ("library", &ours["library"]["seen"], &library["pattern"]),
        (
            "library agrees",
            &ours["library"]["agrees"],
            &library["agrees"],
        ),
        (
            "3p C>T",
            &sites["3p_last_c_to_t"]["rate"],
            &library["three_prime_c_to_t"],
        ),
        (
            "3p C sites",
            &sites["3p_last_c_to_t"]["sites"],
            &library["c_sites"],
        ),
        (
            "3p G>A",
            &sites["3p_last_g_to_a"]["rate"],
            &library["three_prime_g_to_a"],
        ),
        (
            "3p G sites",
            &sites["3p_last_g_to_a"]["sites"],
            &library["g_sites"],
        ),
        (
            "3p CpG C>T",
            &sites["3p_cpg_c_to_t"]["rate"],
            &library["cpg_c_to_t"],
        ),
        (
            "3p CpG G>A",
            &sites["3p_cpg_g_to_a"]["rate"],
            &library["cpg_g_to_a"],
        ),
        (
            "treatment",
            &ours["treatment"]["seen"],
            &treatment["pattern"],
        ),
        (
            "treatment agrees",
            &ours["treatment"]["agrees"],
            &treatment["agrees"],
        ),
        (
            "5p first",
            &sites["5p_first_c_to_t"]["rate"],
            &treatment["first_base"],
        ),
        (
            "5p first sites",
            &sites["5p_first_c_to_t"]["sites"],
            &treatment["sites"],
        ),
        (
            "5p second",
            &sites["5p_second_c_to_t"]["rate"],
            &treatment["second_base"],
        ),
        (
            "5p background",
            &sites["5p_background_c_to_t"]["rate"],
            &treatment["background"],
        ),
        (
            "5p first CpG",
            &sites["5p_first_cpg_c_to_t"]["rate"],
            &treatment["first_base_cpg"],
        ),
        (
            "5p first CpG sites",
            &sites["5p_first_cpg_c_to_t"]["sites"],
            &treatment["cpg_sites"],
        ),
        (
            "3p CpG sites",
            &Value::from(cpg_sites),
            &library["cpg_sites"],
        ),
    ];
    compared
        .into_iter()
        .filter(|(_, ours, theirs)| ours != theirs)
        .map(|(name, _, _)| name)
        .collect()
}

/// The pattern of a run of `profile` on a fixture.
fn pattern_of(test: &str, input: &str, more: &[&str]) -> Value {
    run(test, input, more).json()["strata"][0]["pattern"].clone()
}

#[test]
fn calls_rates_and_sites_are_those_of_pmdshodh() {
    for (case, kind, library, treatment) in KINDS {
        let recorded = fs::read_to_string(
            repository()
                .join("tests/golden/pmdshodh")
                .join(case)
                .join("case.toml"),
        )
        .expect("case.toml");
        assert!(
            recorded.contains(&format!(
                "\"{kind}.bam\", \"--library\", \"{library}\", \"--treatment\", \"{treatment}\""
            )),
            "{case}: not run as this test thinks"
        );
        let theirs = &golden(case)["mode_check"];
        let ours = pattern_of(
            case,
            &format!("kinds/{kind}.bam"),
            &["--library", library, "--treatment", treatment],
        );
        if kind == "ss_none_short" {
            // pmdshodh counts a 5' position only where more than 10 bases
            // follow it; here the background takes in the damage of the 3'
            // end of reads of 26 to 34 bases.
            assert_eq!(differences(theirs, &ours), ["5p background"], "{case}");
            let rate = |value: &Value| value.as_f64().expect("a rate");
            let ours = rate(&ours["sites"]["5p_background_c_to_t"]["rate"]);
            let theirs = rate(&theirs["treatment"]["background"]);
            assert!(ours > 2.0 * theirs, "{ours} and {theirs}");
        } else {
            assert_eq!(differences(theirs, &ours), [""; 0], "{case}");
        }
    }
}

/// The other golden cases `pmdshodh/*`, run with its defaults: no call on so
/// few reads, but the rates and sites.
#[test]
fn sites_are_those_of_pmdshodh_on_other_fixtures() {
    for (case, input, more, expected) in [
        ("library", "library.sam", &[][..], &[][..]),
        // Each read a molecule of its own, as pmdshodh scores them.
        (
            "library-pairs",
            "library_pairs.sam",
            &["--pairs", "reads"],
            &[],
        ),
        // pmdshodh scores reads whatever their flags.
        ("flags", "flags.sam", &["--exclude-flags", "unmapped"], &[]),
        ("indels", "indels.sam", &[], &[]),
        ("softclip", "softclip.sam", &[], &[]),
        (
            "edges-deletion-and-clip",
            "pmdtools_edges_deletion_and_clip.sam",
            &[],
            &[],
        ),
        ("edges-plain", "pmdtools_edges_plain.sam", &[], &[]),
        // The C at the second base of `c_before_deletion` is in CpG context
        // on the reference, before a deleted G; pmdshodh takes its context
        // from the base after the deletion.
        (
            "edges-indel-context",
            "pmdtools_edges_indel_context.sam",
            &[],
            &["5p second"],
        ),
    ] {
        let theirs = &golden(case)["mode_check"];
        let ours = pattern_of(case, input, more);
        assert_eq!(differences(theirs, &ours), expected, "{case}");
    }
    // With the default flags of this tool, fewer reads.
    let theirs = &golden("flags")["mode_check"];
    let ours = pattern_of("flags-default", "flags.sam", &[]);
    // One of the reads it leaves out begins with a C in CpG context.
    assert_eq!(
        differences(theirs, &ours),
        ["5p first CpG", "5p first CpG sites"]
    );
}

#[test]
fn a_note_says_what_disagrees() {
    let ss_half = run("ss-half-as-ds", "kinds/ss_half.bam", &[]);
    assert!(
        ss_half.stderr.ends_with(
            "  note: at the 3′ end the reads show C>T (29.7 %) more often than G>A (0.2 %), as \
             single-stranded libraries do; they were counted as --library ds\n  note: outside \
             CpG context the reads show C>T at 30.5 % of the first 5′ bases but at 0.0 % of the \
             second, as after UDG-half treatment; they were counted as --treatment none\n"
        ),
        "{}",
        ss_half.stderr
    );
    let pattern = &ss_half.json()["strata"][0]["pattern"];
    assert_eq!(pattern["library"]["agrees"], false);
    assert_eq!(pattern["treatment"]["agrees"], false);
    // The report says it under the numbers of all reads.
    let page = ss_half.report();
    assert!(page.contains(
        "<p class=\"pattern\">Kind of library that the damage shows: single-stranded, \
         UDG-half. Not what the reads were counted as:</p>\n<ul class=\"pattern-notes\">\n\
         <li>At the 3′ end the reads show C&gt;T (29.7 %) more often than G&gt;A (0.2 %), as \
         single-stranded libraries do; they were counted as --library ds.</li>\n<li>Outside CpG \
         context"
    ));

    // As counted: no note.
    let as_counted = run(
        "ss-half",
        "kinds/ss_half.bam",
        &["--library", "ss", "--treatment", "half"],
    );
    assert!(
        !as_counted.stderr.contains("note:"),
        "{}",
        as_counted.stderr
    );
    assert!(as_counted.report().contains(
        "<p class=\"pattern\">Kind of library that the damage shows: single-stranded, \
         UDG-half. It fits what the reads were counted as.</p>\n"
    ));

    // No call: no note, and the report says what is not clear.
    let modern = run("modern", "kinds/modern.bam", &[]);
    assert!(!modern.stderr.contains("note:"), "{}", modern.stderr);
    assert!(modern.report().contains(
        "<p class=\"pattern\">Kind of library that the damage shows: strandedness not clear, \
         treatment not clear.</p>\n"
    ));
}

#[test]
fn a_group_can_disagree_where_all_reads_do_not() {
    // Two read groups: an untreated double-stranded library and an untreated
    // single-stranded one. Together their 3' ends show no clear pattern.
    let all = run("mixed", "kinds/mixed.bam", &[]);
    assert!(!all.stderr.contains("note:"), "{}", all.stderr);
    assert_eq!(
        all.json()["strata"][0]["pattern"]["library"]["seen"],
        Value::Null
    );

    let grouped = run("mixed-grouped", "kinds/mixed.bam", &["--by", "read-group"]);
    assert!(
        grouped.stderr.ends_with(
            "  note: the damage of 1 group of the tables shows another kind of library than \
             --library ds --treatment none: ss_none (strata[].pattern in \
             damageprofiler-rs.json)\n"
        ),
        "{}",
        grouped.stderr
    );
    let summary = grouped.json();
    let strata = summary["strata"].as_array().expect("strata");
    let seen: Vec<(&str, &Value, &Value)> = strata
        .iter()
        .map(|stratum| {
            (
                stratum["name"].as_str().expect("a name"),
                &stratum["pattern"]["library"]["seen"],
                &stratum["pattern"]["library"]["agrees"],
            )
        })
        .collect();
    assert_eq!(
        seen,
        [
            ("all", &Value::Null, &Value::Null),
            ("ds_none", &Value::from("ds"), &Value::from(true)),
            ("ss_none", &Value::from("ss"), &Value::from(false)),
        ]
    );
    // Counted as single-stranded, the other group disagrees.
    let as_single = run(
        "mixed-as-single",
        "kinds/mixed.bam",
        &["--by", "read-group", "--library", "ss"],
    );
    assert!(
        as_single.stderr.ends_with(
            "  note: the damage of 1 group of the tables shows another kind of library than \
             --library ss --treatment none: ds_none (strata[].pattern in \
             damageprofiler-rs.json)\n"
        ),
        "{}",
        as_single.stderr
    );
    // A group too small for the tables is not named.
    let few = run(
        "mixed-few",
        "kinds/mixed.bam",
        &["--by", "read-group", "--min-reads-per-stratum", "8001"],
    );
    assert!(!few.stderr.contains("note:"), "{}", few.stderr);
}

#[test]
fn a_window_shorter_than_the_background_calls_no_treatment() {
    for (window, seen) in [("25", Value::from("none")), ("24", Value::Null)] {
        let summary = run(
            &format!("window-{window}"),
            "kinds/ds_none.bam",
            &["--window", window],
        )
        .json();
        let pattern = &summary["strata"][0]["pattern"];
        assert_eq!(pattern["treatment"]["seen"], seen, "--window {window}");
        assert_eq!(pattern["library"]["seen"], "ds", "--window {window}");
        let background = pattern["sites"]["5p_background_c_to_t"]["sites"]
            .as_u64()
            .expect("a count");
        assert_eq!(background == 0, window == "24", "--window {window}");
    }
}

/// Reads of 30 bases whose last base shows `G>A` only where it ends a CpG:
/// 600 end on `CG`, 180 of them read `CA`; 600 end on `AC`, 120 of them read
/// `AT`. At the last base in any context, `G>A` (30 %) is not twice `C>T`
/// (20 %), so the strandedness comes from the CpG at the end.
fn ending_on_a_cpg() -> String {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR")).join("pattern");
    fs::create_dir_all(&directory).expect("a folder");
    let mut sam = String::from("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chrT\tLN:1000\n");
    let stem = "A".repeat(28);
    let mut read = |name: String, position: u32, bases: String, md: &str| {
        sam.push_str(&format!(
            "{name}\t0\tchrT\t{position}\t37\t30M\t*\t0\t0\t{bases}\t{}\tMD:Z:{md}\n",
            "I".repeat(30)
        ));
    };
    for index in 0..600 {
        if index < 180 {
            read(format!("cg{index}"), 1, format!("{stem}CA"), "29G0");
        } else {
            read(format!("cg{index}"), 1, format!("{stem}CG"), "30");
        }
        if index < 120 {
            read(format!("ac{index}"), 101, format!("{stem}AT"), "29C0");
        } else {
            read(format!("ac{index}"), 101, format!("{stem}AC"), "30");
        }
    }
    let path = directory.join("ending_on_a_cpg.sam");
    fs::write(&path, sam).expect("SAM written");
    path.to_string_lossy().into_owned()
}

#[test]
fn the_cpg_at_the_end_can_make_the_call() {
    let input = ending_on_a_cpg();
    let as_counted = run("cpg-end", &input, &[]);
    assert!(
        !as_counted.stderr.contains("note:"),
        "{}",
        as_counted.stderr
    );
    let pattern = &as_counted.json()["strata"][0]["pattern"];
    assert_eq!(
        pattern["library"],
        serde_json::json!({"seen": "ds", "agrees": true, "by_cpg": true})
    );
    let sites = &pattern["sites"];
    for (name, numbers) in [
        ("3p_last_c_to_t", (600, 120)),
        ("3p_last_g_to_a", (600, 180)),
        ("3p_cpg_c_to_t", (600, 0)),
        ("3p_cpg_g_to_a", (600, 180)),
    ] {
        let site = &sites[name];
        assert_eq!(
            (site["sites"].as_u64(), site["changed"].as_u64()),
            (Some(numbers.0), Some(numbers.1)),
            "{name}"
        );
    }

    let as_single = run("cpg-end-as-single", &input, &["--library", "ss"]);
    assert!(
        as_single.stderr.ends_with(
            "  note: at a CpG at the 3′ end the reads show G>A (30.0 %) more often than C>T \
             (0.0 %), as double-stranded libraries do; they were counted as --library ss\n"
        ),
        "{}",
        as_single.stderr
    );
}
