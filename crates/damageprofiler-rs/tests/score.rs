//! `score` against the scores of PMDtools 0.60, and what else it does.
//!
//! What PMDtools writes comes from the cases `scores*` in
//! `tests/golden/pmdtools`, recorded from the pinned container.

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

fn fixture(name: &str) -> String {
    let path = repository().join("tests/fixtures").join(name);
    path.to_string_lossy().into_owned()
}

fn scratch(name: &str) -> PathBuf {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR")).join("score");
    fs::create_dir_all(&directory).expect("a directory");
    directory.join(name)
}

/// Runs `score` and gives its exit code, standard output and standard error.
fn run(arguments: &[&str]) -> (i32, Vec<u8>, String) {
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .arg("score")
        .args(arguments)
        .output()
        .expect("the command runs");
    (
        output.status.code().expect("an exit code"),
        output.stdout,
        String::from_utf8_lossy(&output.stderr).into_owned(),
    )
}

/// The reads that a successful run writes as SAM text.
fn sam(input: &str, more: &[&str]) -> Vec<String> {
    let input = fixture(input);
    let mut arguments = vec!["-i", &input, "-o", "-", "--output-format", "sam"];
    arguments.extend(more);
    let (code, stdout, stderr) = run(&arguments);
    assert_eq!(code, 0, "{stderr}");
    let text = String::from_utf8(stdout).expect("text");
    text.lines()
        .filter(|line| !line.starts_with('@'))
        .map(str::to_owned)
        .collect()
}

/// The table of a run, each line split.
fn table(input: &str, more: &[&str]) -> Vec<Vec<String>> {
    let input = fixture(input);
    let mut arguments = vec!["-i", &input, "--table", "-"];
    arguments.extend(more);
    let (code, stdout, stderr) = run(&arguments);
    assert_eq!(code, 0, "{stderr}");
    let text = String::from_utf8(stdout).expect("text");
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some("read\tflag\treference\tposition\tscore\tsites")
    );
    lines
        .map(|line| line.split('\t').map(str::to_owned).collect())
        .collect()
}

/// The scores of a run by the name of the read.
fn scores(input: &str, more: &[&str]) -> BTreeMap<String, String> {
    table(input, more)
        .into_iter()
        .map(|line| (line[0].clone(), line[4].clone()))
        .collect()
}

/// The reads that PMDtools wrote in a golden case.
fn pmdtools(case: &str) -> Vec<String> {
    let path = repository().join(format!("tests/golden/pmdtools/{case}/expected/scored.sam"));
    let text = fs::read_to_string(&path).unwrap_or_else(|error| panic!("{case}: {error}"));
    text.lines()
        .filter(|line| !line.starts_with('@'))
        .map(str::to_owned)
        .collect()
}

fn score_of(line: &str) -> Option<&str> {
    line.split('\t')
        .find_map(|field| field.strip_prefix("DS:Z:"))
}

fn name_of(line: &str) -> String {
    line.split('\t').next().expect("a name").to_owned()
}

/// The library modes: name of the case, and the options.
const MODES: [(&str, [&str; 4]); 6] = [
    ("ds-none", ["--library", "ds", "--treatment", "none"]),
    ("ds-half", ["--library", "ds", "--treatment", "half"]),
    ("ds-full", ["--library", "ds", "--treatment", "full"]),
    ("ss-none", ["--library", "ss", "--treatment", "none"]),
    ("ss-half", ["--library", "ss", "--treatment", "half"]),
    ("ss-full", ["--library", "ss", "--treatment", "full"]),
];

const COMPAT: [&str; 2] = ["--compat", "pmdtools-0.60"];

#[test]
fn compat_writes_the_reads_that_pmdtools_writes() {
    let same = |case: &str, input: &str, more: &[&str]| {
        let mut arguments = COMPAT.to_vec();
        arguments.extend(more);
        let ours = sam(input, &arguments);
        // Without a threshold all reads are written; PMDtools leaves out
        // those that it does not score.
        let ours: Vec<&String> = ours
            .iter()
            .filter(|line| score_of(line).is_some())
            .collect();
        let theirs = pmdtools(case);
        assert!(!theirs.is_empty(), "{case}");
        assert_eq!(ours, theirs.iter().collect::<Vec<_>>(), "{case}");
    };
    for (case, options) in MODES {
        same(&format!("scores-{case}"), "pmdtools_scores.sam", &options);
    }
    same(
        "scores-min-baseq",
        "pmdtools_scores.sam",
        &["--min-baseq", "20"],
    );
    same(
        "scores-threshold",
        "pmdtools_scores.sam",
        &["--threshold", "1", "--upper-threshold", "4.4"],
    );
    same("scores", "basic.sam", &[]);
    same("scores-softclip", "softclip.sam", &[]);
    same("scores-indels", "indels.sam", &[]);
}

/// `pmdtools_scores.sam` without the read that has no `MD` tag, which is an
/// error without `--compat`.
fn with_tags() -> String {
    let path = scratch("with_tags.sam");
    let text = fs::read_to_string(fixture("pmdtools_scores.sam")).expect("the fixture");
    let kept: String = text
        .split_inclusive('\n')
        .filter(|line| !line.starts_with("tagless"))
        .collect();
    // Tests run at the same time; each gets a whole file.
    let own = path.with_extension(format!("{:?}.sam", std::thread::current().id()));
    fs::write(&own, kept).expect("a file");
    own.to_string_lossy().into_owned()
}

/// Without `--compat`, the scores of a double-stranded library are those of
/// PMDtools but for its slips (`docs/deviations.md`).
#[test]
fn native_scores_differ_by_the_slips_of_pmdtools_only() {
    let input = with_tags();
    // D-29, D-32, and D-46 to D-48.
    let everywhere = [
        "1_insertion_then_deletion",
        "3_reverse_k",
        "no_zero_deletion",
    ];
    let untreated = [
        "1_reverse_clip_deletion",
        "sample_text",
        "sample_text_reverse",
        "name_UDG",
        "ends_text",
        "lowercase",
    ];
    // D-28, a G at the first base of a read that ends in C, and D-30.
    let context = [
        "0_plain03",
        "0_plain05",
        "0_plain18",
        "0_plain19",
        "0_plain22",
        "0_plain29",
        "0_plain31",
        "0_plain34",
        "0_plain37",
        "2_c_before_deletion",
        "2_c_before_insertion",
        "2_g_after_deletion",
        "7_slip_wrap",
        "8_read0402",
        "8_read0738",
        "around",
    ];
    for ((case, options), more) in MODES.iter().zip([&untreated[..], &context, &context]) {
        let mut expected: Vec<&str> = everywhere.iter().chain(more).copied().collect();
        expected.sort_unstable();
        let ours = scores(&input, options);
        let theirs = pmdtools(&format!("scores-{case}"));
        let mut differ: Vec<String> = theirs
            .iter()
            .filter(|line| ours[&name_of(line)] != score_of(line).expect("a score"))
            .map(|line| name_of(line))
            .collect();
        differ.sort_unstable();
        assert_eq!(differ, expected, "{case}");
        // PMDtools leaves these out (D-45).
        for name in ["6_hard_clipped", "6_skipped", "6_padded", "one_base"] {
            assert!(!theirs.iter().any(|line| name_of(line) == name));
            assert_ne!(ours[name], "NA", "{name}");
        }
    }
}

/// A single-stranded library has one term for each `C`, as in pmdshodh, not
/// the two of PMDtools (D-49).
#[test]
fn single_stranded_scores_are_those_of_pmdshodh() {
    for treatment in ["none", "full"] {
        let path = repository().join(format!(
            "tests/golden/pmdshodh/score-ss-{treatment}/expected/scores.tsv"
        ));
        let theirs = fs::read_to_string(path).expect("the golden case");
        let ours = table(
            "pmdtools_edges_plain.sam",
            &["--library", "ss", "--treatment", treatment],
        );
        assert_eq!(ours.len(), theirs.lines().count() - 1);
        let mut differ = Vec::new();
        for (ours, theirs) in ours.iter().zip(theirs.lines().skip(1)) {
            let theirs: Vec<&str> = theirs.split('\t').collect();
            assert_eq!(ours[0], theirs[0]);
            let score: f64 = theirs[2].parse().expect("a score");
            let rounded: f64 = ours[4].parse().expect("a score");
            if (rounded - score).abs() > 0.000_501 || ours[5] != theirs[3] {
                differ.push(theirs[0]);
            }
        }
        // A `C` before a deleted `G` is in CpG context here (D-37).
        let expected: &[&str] = if treatment == "full" {
            &["plain18", "plain19", "plain29", "plain37"]
        } else {
            &[]
        };
        assert_eq!(differ, expected, "{treatment}");
    }
}

/// After UDG-half, damage is left at the last base of both ends. Without a
/// reference, the last `C` of `ends_no_text` has no known context.
#[test]
fn both_ends_count_after_udg_half_in_a_single_stranded_library() {
    let input = with_tags();
    let sites = |treatment: &str| -> BTreeMap<String, String> {
        table(&input, &["--library", "ss", "--treatment", treatment])
            .into_iter()
            .map(|line| (line[0].clone(), line[5].clone()))
            .collect()
    };
    let (half, full) = (sites("half"), sites("full"));
    let number = |text: &String| text.parse::<u32>().expect("a number");
    // C first and last, neither in CpG context.
    assert_eq!(
        number(&half["ends_no_text"]),
        number(&full["ends_no_text"]) + 2
    );
}

#[test]
fn every_format_of_input_gives_the_same_scores() {
    let expected = scores("basic.sam", &[]);
    let fasta = fixture("ref1.fa");
    for input in [
        "bam/basic.sam.gz",
        "cram/basic.v30.cram",
        "cram/basic.v31.cram",
    ] {
        assert_eq!(scores(input, &["-r", &fasta]), expected, "{input}");
        let compat = [&COMPAT[..], &["-r", &fasta]].concat();
        assert_eq!(scores(input, &compat), expected, "{input}, compat");
    }
    // With the reference no tag is needed.
    let untagged = scores("basic_chrT_no_md.sam", &["-r", &fixture("chrT.fa")]);
    assert_eq!(untagged, expected);
    let (code, _, stderr) = run(&["-i", &fixture("basic_chrT_no_md.sam"), "--table", "-"]);
    assert_eq!(code, 2);
    assert!(stderr.contains("has no MD tag"), "{stderr}");
}

#[test]
fn reads_are_written_as_they_were_but_for_the_tag() {
    let fixture_lines: Vec<String> = fs::read_to_string(fixture("flags.sam"))
        .expect("the fixture")
        .lines()
        .filter(|line| !line.starts_with('@'))
        .map(str::to_owned)
        .collect();
    assert_eq!(sam("flags.sam", &["--no-tag"]), fixture_lines);
    let tagged = sam("flags.sam", &[]);
    assert_eq!(tagged.len(), fixture_lines.len());
    for (line, before) in tagged.iter().zip(&fixture_lines) {
        let flag: u16 = before.split('\t').nth(1).unwrap().parse().unwrap();
        match line.strip_prefix(before.as_str()) {
            Some("") => assert_ne!(flag & 4, 0, "{line}"),
            Some(added) => assert!(added.starts_with("\tDS:Z:"), "{line}"),
            None => panic!("{line}"),
        }
    }
    // The score of an earlier run is replaced, also where there is none now.
    let input = with_tags();
    let again = sam(&input, &[]);
    let line = again
        .iter()
        .find(|line| line.starts_with("scored_before"))
        .expect("the read");
    assert_eq!(line.matches("DS:Z:").count(), 1);
    assert!(line.ends_with("XX:Z:after\tDS:Z:4.366"), "{line}");
    let stale = scratch("stale.sam");
    fs::write(
        &stale,
        "@SQ\tSN:a\tLN:9\nr\t4\t*\t0\t0\t*\t*\t0\t0\tACG\tIII\tDS:Z:3.1\n",
    )
    .expect("a file");
    let lines = sam(&stale.to_string_lossy(), &[]);
    assert_eq!(lines, ["r\t4\t*\t0\t0\t*\t*\t0\t0\tACG\tIII"]);
}

#[test]
fn thresholds_choose_the_reads_that_are_written_and_not_the_table() {
    let all = scores("basic.sam", &[]);
    let table = scratch("threshold.tsv");
    let table = table.to_string_lossy();
    let kept = sam(
        "basic.sam",
        &[
            "--threshold=-0.5",
            "--upper-threshold",
            "4",
            "--table",
            &table,
        ],
    );
    let expected: Vec<&String> = all
        .iter()
        .filter(|(_, score)| (-0.5..4.0).contains(&score.parse::<f64>().unwrap()))
        .map(|(name, _)| name)
        .collect();
    let mut names: Vec<String> = kept.iter().map(|line| name_of(line)).collect();
    names.sort_unstable();
    assert!(names.len() > 5 && names.len() < all.len());
    assert_eq!(names.iter().collect::<Vec<_>>(), expected);
    let lines = fs::read_to_string(&*table).expect("the table");
    assert_eq!(lines.lines().count(), all.len() + 1);
    // A read without a score passes no threshold.
    let kept = sam("flags.sam", &["--threshold=-1000"]);
    assert!(kept.iter().all(|line| score_of(line).is_some()));
    assert!(kept.len() < sam("flags.sam", &[]).len());
}

/// The table names a read as SAM does.
#[test]
fn the_table_has_flag_reference_and_position_of_the_read() {
    for input in ["flags.sam", "two_refs.sam"] {
        let text = fs::read_to_string(fixture(input)).expect("the fixture");
        let expected: Vec<Vec<&str>> = text
            .lines()
            .filter(|line| !line.starts_with('@'))
            .map(|line| line.split('\t').take(4).collect())
            .collect();
        let ours = table(input, &[]);
        let ours: Vec<&[String]> = ours.iter().map(|line| &line[..4]).collect();
        assert_eq!(ours, expected, "{input}");
    }
}

/// With a reference the bases come from it. Tags that give others are counted.
#[test]
fn the_reference_wins_over_md_tags() {
    let original = fs::read_to_string(fixture("basic_chrT.sam")).expect("the fixture");
    let line = original
        .lines()
        .find(|line| line.starts_with("read036\t"))
        .expect("read036");
    let wrong_line = line.replace("NM:i:0\tMD:Z:68", "NM:i:1\tMD:Z:0C67");
    assert_ne!(line, wrong_line);
    let wrong = scratch("wrong_md.sam");
    fs::write(&wrong, original.replacen(line, &wrong_line, 1)).expect("written");
    let right = fixture("basic_chrT.sam");
    let fasta = fixture("chrT.fa");
    let warning = "warning: 1 with an MD tag that gives other bases than the reference";
    for threads in ["1", "3"] {
        let scored = |input: &str| run(&["-i", input, "--table", "-", "-r", &fasta, "-@", threads]);
        let (right, wrong) = (scored(&right), scored(&wrong.to_string_lossy()));
        assert_eq!((right.0, wrong.0), (0, 0));
        assert_eq!(right.1, wrong.1);
        assert!(wrong.2.contains(warning), "{}", wrong.2);
        assert!(!right.2.contains("warning"), "{}", right.2);
    }
}

#[test]
fn threads_do_not_change_the_output() {
    let input = fixture("simulated.sam");
    let written = |threads: &str, name: &str| {
        let output = scratch(name);
        let output = output.to_string_lossy();
        let (code, table, stderr) =
            run(&["-i", &input, "-o", &output, "--table", "-", "-@", threads]);
        assert_eq!(code, 0, "{stderr}");
        assert!(stderr.contains("2000 of 2000 records scored; 2000 written"));
        (sam(&output, &["--no-tag"]), table)
    };
    let one = written("1", "one.bam");
    assert_eq!(one.0.len(), 2000);
    assert!(one.0.iter().all(|line| score_of(line).is_some()));
    for threads in ["2", "5"] {
        assert!(
            written(threads, &format!("{threads}.bam")) == one,
            "{threads}"
        );
    }
}

/// The header keeps its lines and gets one for this program.
#[test]
fn the_program_is_in_the_header() {
    let input = fixture("basic.sam");
    let (code, stdout, _) = run(&["-i", &input, "-o", "-", "--output-format", "sam"]);
    assert_eq!(code, 0);
    let text = String::from_utf8(stdout).unwrap();
    let header: Vec<&str> = text
        .lines()
        .take_while(|line| line.starts_with('@'))
        .collect();
    let before = fs::read_to_string(&input).unwrap();
    let before: Vec<&str> = before
        .lines()
        .take_while(|line| line.starts_with('@'))
        .collect();
    assert_eq!(header[..before.len()], before);
    assert_eq!(header.len(), before.len() + 1);
    let line = header[before.len()];
    assert!(line.starts_with("@PG\tID:damageprofiler-rs\tPN:damageprofiler-rs\t"));
    assert!(line.contains(" score -i ") && line.ends_with("--output-format sam"));
}

#[test]
fn cram_is_written_with_a_reference() {
    let output = scratch("basic.cram");
    let output = output.to_string_lossy();
    let (input, fasta) = (fixture("basic.sam"), fixture("ref1.fa"));
    let (code, _, stderr) = run(&["-i", &input, "-o", &output, "-r", &fasta]);
    assert_eq!(code, 0, "{stderr}");
    let lines = sam(&output, &["-r", &fasta, "--no-tag"]);
    let tags: Vec<_> = lines.iter().map(|line| score_of(line)).collect();
    let expected = sam("basic.sam", &[]);
    assert_eq!(
        tags,
        expected
            .iter()
            .map(|line| score_of(line))
            .collect::<Vec<_>>()
    );
}

#[test]
fn a_command_line_that_makes_no_sense_is_refused() {
    let input = scratch("refused.sam");
    fs::copy(fixture("basic.sam"), &input).expect("a copy");
    let before = fs::read(&input).unwrap();
    let input = input.to_string_lossy();
    let output = scratch("refused.bam");
    let output = output.to_string_lossy();
    // The same file by another name.
    fs::write(&*output, "something").expect("a file");
    let again = scratch("../score/refused.bam");
    let again = again.to_string_lossy();
    let other = fixture("chrT.fa");
    let text = scratch("refused.txt");
    let text = text.to_string_lossy();
    for (more, code, why) in [
        (&[][..], 1, "--output"),
        (&["-o", &text], 1, "--output-format"),
        (&["-o", "x.cram"], 1, "--reference"),
        (&["-o", "-", "--table", "-"], 1, "the same file"),
        (&["--table", "-", "--threshold", "3"], 1, "--output"),
        (&["-o", &output, "--table", &again], 1, "the same file"),
        (
            &["-o", &output, "-r", &other],
            2,
            "the reference does not fit the input",
        ),
        (
            &["-o", &output, "-t", "3", "--upper-threshold", "3"],
            1,
            "no score",
        ),
        (&["-o", &output, "-t", "nan"], 1, "not a number"),
        (&["-o", &input], 2, "is the input"),
        (&["--table", &input], 2, "is the input"),
        (&["-o", "/nonexistent/x.bam"], 2, "cannot write"),
        (
            &["-o", &output, "-r", "/nonexistent/x.fa"],
            2,
            "nonexistent",
        ),
    ] {
        let (exit, _, stderr) = run(&[&["-i", &input], more].concat());
        assert_eq!(exit, code, "{more:?}: {stderr}");
        assert!(stderr.contains(why), "{more:?}: {stderr}");
    }
    assert_eq!(fs::read(&*input).unwrap(), before, "the input is as it was");
    assert_eq!(
        fs::read(&*output).unwrap(),
        b"something",
        "so is the output"
    );
}
