//! `rescale` against mapDamage 2.2.3, and what else it does.
//!
//! What mapDamage writes comes from the cases in
//! `tests/golden/mapdamage-rescale`, recorded from the pinned container.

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

fn scratch(name: &str) -> String {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR")).join("rescale");
    fs::create_dir_all(&directory).expect("a directory");
    directory.join(name).to_string_lossy().into_owned()
}

/// Runs a command and gives its exit code, standard output and standard error.
fn run(arguments: &[&str]) -> (i32, Vec<u8>, String) {
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .args(arguments)
        .output()
        .expect("the command runs");
    (
        output.status.code().expect("an exit code"),
        output.stdout,
        String::from_utf8_lossy(&output.stderr).into_owned(),
    )
}

fn reads_of(text: &str) -> Vec<String> {
    text.lines()
        .filter(|line| !line.starts_with('@'))
        .map(str::to_owned)
        .collect()
}

/// The reads that a successful run writes as SAM text, and what it says.
fn rescaled(input: &str, table: &str, more: &[&str]) -> (Vec<String>, String) {
    let mut arguments = vec!["rescale", "-i", input, "--correction", table];
    arguments.extend(["-o", "-", "--output-format", "sam"]);
    arguments.extend(more);
    let (code, stdout, stderr) = run(&arguments);
    assert_eq!(code, 0, "{stderr}");
    (reads_of(&String::from_utf8(stdout).expect("text")), stderr)
}

/// The reads that mapDamage wrote in a golden case.
fn mapdamage(case: &str) -> Vec<String> {
    let path = repository().join(format!(
        "tests/golden/mapdamage-rescale/{case}/expected/rescaled.sam"
    ));
    let text = fs::read_to_string(&path).unwrap_or_else(|error| panic!("{case}: {error}"));
    let reads = reads_of(&text);
    assert!(!reads.is_empty(), "{case}");
    reads
}

fn column(line: &str, index: usize) -> &str {
    line.split('\t').nth(index).expect("the column")
}

fn sum_of(line: &str) -> Option<f64> {
    line.split('\t')
        .find_map(|field| field.strip_prefix("MR:f:"))
        .map(|sum| sum.parse().expect("a number"))
}

const COMPAT: [&str; 2] = ["--compat", "mapdamage-2.2.3"];

#[test]
fn compat_writes_the_reads_that_mapdamage_writes() {
    let table = fixture("rescale.csv");
    let own = fixture("mapdamage/correct_prob.csv");
    let shapes = ("rescale.sam", "library.fa");
    for (case, (input, reference), table, more) in [
        (
            "own-test",
            ("mapdamage/test.bam", "mapdamage/fake1.fasta"),
            &own,
            &[][..],
        ),
        ("shapes", shapes, &table, &[]),
        (
            "shapes-lengths",
            shapes,
            &table,
            &["--length-5p", "3", "--length-3p", "1"],
        ),
        ("simulated", ("simulated.sam", "simulated.fa"), &table, &[]),
    ] {
        let reference = fixture(reference);
        let more = [&COMPAT[..], &["-r", &reference], more].concat();
        let (ours, _) = rescaled(&fixture(input), table, &more);
        let theirs = mapdamage(case);
        assert_eq!(ours.len(), theirs.len(), "{case}");
        for (ours, theirs) in ours.iter().zip(&theirs) {
            assert_eq!(ours, theirs, "{case}");
        }
    }
}

/// mapDamage compares the bases after a skipped region with those of the
/// region (D-23); this tool with those they are aligned to.
#[test]
fn a_skipped_region_does_not_shift_the_reference() {
    let reference = fixture("ref1.fa");
    let more = [&COMPAT[..], &["-r", &reference]].concat();
    let input = fixture("skipped_regions.sam");
    let (ours, _) = rescaled(&input, &fixture("rescale.csv"), &more);
    let differ: Vec<bool> = ours
        .iter()
        .zip(mapdamage("skipped-regions"))
        .map(|(ours, theirs)| *ours != theirs)
        .collect();
    let skipped: Vec<bool> = ours
        .iter()
        .map(|line| column(line, 5).contains('N'))
        .collect();
    assert_eq!(differ, skipped);
    assert!(skipped.contains(&true) && skipped.contains(&false));
}

/// Without `--compat` the reads that are neither clipped nor of a pair are
/// the same.
#[test]
fn the_rules_differ_for_clipped_reads_and_pairs_only() {
    let reference = fixture("library.fa");
    let input = fixture("rescale.sam");
    let table = fixture("rescale.csv");
    let (ours, said) = rescaled(&input, &table, &["-r", &reference]);
    let before = reads_of(&fs::read_to_string(&input).expect("the fixture"));
    let mut lowered = 0;
    for (ours, before) in ours.iter().zip(&before) {
        let (new, old) = (column(ours, 10).bytes(), column(before, 10).bytes());
        lowered += new.zip(old).filter(|(new, old)| new < old).count();
    }
    // A quality of 0 stays what it is and does not count.
    let expected = format!("152 of 154 records rescaled, {lowered} bases with a lower quality");
    assert!(said.contains(&expected), "{expected}: {said}");
    let mut same = 0;
    for (ours, theirs) in ours.iter().zip(mapdamage("shapes")) {
        let flag: u16 = column(ours, 1).parse().expect("a flag");
        if flag & 1 == 0 && !column(ours, 5).contains(['S', 'H']) {
            assert_eq!(*ours, theirs);
            same += 1;
        } else {
            // Every read of a pair is rescaled.
            assert!(sum_of(ours).is_some(), "{ours}");
        }
    }
    assert!(same > 80);
}

/// Five positions at each end, each number another one.
const TABLE: &str = "\
stratum\tend\tposition\tC>T\tG>A
all\t5p\t1\t0.01\t0.11
all\t5p\t2\t0.02\t0.12
all\t5p\t3\t0.03\t0.13
all\t5p\t4\t0.04\t0.14
all\t5p\t5\t0.05\t0.15
all\t3p\t1\t0.21\t0.31
all\t3p\t2\t0.22\t0.32
all\t3p\t3\t0.23\t0.33
all\t3p\t4\t0.24\t0.34
all\t3p\t5\t0.25\t0.35
library=x\t5p\t1\t0.9\t0.9
";

/// Reads with one substitution each: which probability is taken by either set
/// of rules, and that the quality of that base is changed and no other.
#[test]
fn the_end_and_the_position_choose_the_probability() {
    // Flag, CIGAR, bases, MD, distance to the mate, the base that changes, the
    // probability by the native rules and by those of mapDamage.
    type Case = (
        u16,
        &'static str,
        &'static str,
        &'static str,
        i32,
        usize,
        f64,
        Option<f64>,
    );
    let cases: [Case; 22] = [
        (0, "10M", "TAAAAAAAAA", "0C9", 0, 0, 0.01, Some(0.01)),
        (0, "10M", "CCCCCCCCCA", "9G0", 0, 9, 0.31, Some(0.31)),
        (0, "10M", "AAAAAAAAAT", "9C0", 0, 9, 0.21, Some(0.21)),
        (0, "10M", "ACCCCCCCCC", "0G9", 0, 0, 0.11, Some(0.11)),
        (0, "10M", "AAAAAATAAA", "6C3", 0, 6, 0.24, Some(0.24)),
        (16, "10M", "CCCCCCCCCA", "9G0", 0, 9, 0.01, Some(0.01)),
        (16, "10M", "TAAAAAAAAA", "0C9", 0, 0, 0.31, Some(0.31)),
        // The base in the middle is of the 3' end; the one before it is not.
        (0, "3M", "ATA", "1C1", 0, 1, 0.22, Some(0.22)),
        (0, "4M", "ATAA", "1C2", 0, 1, 0.02, Some(0.02)),
        (0, "4M", "AATA", "2C1", 0, 2, 0.22, Some(0.22)),
        // Clipped bases belong to the molecule.
        (0, "2S9M", "GGTAAAAAAAA", "0C8", 0, 2, 0.03, Some(0.01)),
        (0, "2H9M", "TAAAAAAAA", "0C8", 0, 0, 0.03, Some(0.01)),
        (16, "3H9M1S", "TAAAAAAAAA", "0C8", 0, 0, 0.34, Some(0.31)),
        (16, "3S9M1H", "GGGCCCCCCCCA", "8G0", 0, 11, 0.02, Some(0.01)),
        (0, "2H1S9M", "GTAAAAAAAA", "0C8", 0, 1, 0.04, Some(0.01)),
        // A deleted base is not of the read, an inserted one is.
        (0, "1M2D9M", "ATAAAAAAAA", "1^GG0C8", 0, 1, 0.02, Some(0.02)),
        (0, "1M2I9M", "AGGTAAAAAAAA", "1C8", 0, 3, 0.04, Some(0.04)),
        // The first read of a pair has the 5' end of the fragment.
        (97, "4M", "CCCA", "3G0", 60, 3, 0.14, Some(0.14)),
        // The last one has the 3' end, seen from the other strand.
        (145, "10M", "CCCCCCCCCA", "9G0", -60, 9, 0.31, Some(0.01)),
        (161, "10M", "AATAAAAAAA", "2C7", 60, 2, 0.33, Some(0.03)),
        // Reads that do not face each other.
        (65, "10M", "TAAAAAAAAA", "0C9", 60, 0, 0.01, None),
        (145, "10M", "CCCCCCCCCA", "9G0", 60, 9, 0.31, None),
    ];
    let mut text = "@SQ\tSN:one\tLN:1000\n".to_owned();
    for (number, (flag, cigar, bases, md, mate, ..)) in cases.iter().enumerate() {
        let place = if *mate == 0 {
            "*\t0".to_owned()
        } else {
            format!("=\t{}", 300 + mate)
        };
        let scores = "I".repeat(bases.len());
        text += &format!(
            "r{number}\t{flag}\tone\t300\t37\t{cigar}\t{place}\t0\t{bases}\t{scores}\tMD:Z:{md}\n"
        );
    }
    let (input, table) = (scratch("one.sam"), scratch("one.tsv"));
    fs::write(&input, text).expect("written");
    fs::write(&table, TABLE).expect("written");
    let (native, _) = rescaled(&input, &table, &[]);
    let (compat, said) = rescaled(&input, &table, &COMPAT);
    assert!(said.contains("20 of 22 records rescaled, 20 bases with a lower quality"));
    assert!(said.contains("2 left as they were: left out by mapDamage"));
    for (number, case) in cases.iter().enumerate() {
        let (at, by_us, by_them) = (case.5, Some(case.6), case.7);
        for (line, expected) in [(&native[number], by_us), (&compat[number], by_them)] {
            assert_eq!(sum_of(line), expected, "{line}");
            let mut scores = vec![b'I'; case.2.len()];
            if let Some(damage) = expected {
                // The error of a quality of 40 is 0.0001.
                let error: f64 = 1.0 - (1.0 - 1e-4) * (1.0 - damage);
                scores[at] = 33 + (-10.0_f64 * libm::log10(error)).round() as u8;
            }
            assert_eq!(column(line, 10).as_bytes(), scores, "{line}");
        }
    }

    // Further inside than asked for, nothing is damage.
    for (five, three, kept) in [
        ("2", "0", &[0.01, 0.02, 0.11][..]),
        ("0", "5", &[0.21, 0.22, 0.24, 0.31, 0.33, 0.34]),
    ] {
        let lengths = ["--length-5p", five, "--length-3p", three];
        let (fewer, _) = rescaled(&input, &table, &lengths);
        for (line, case) in fewer.iter().zip(&cases) {
            let expected = if kept.contains(&case.6) { case.6 } else { 0.0 };
            assert_eq!(sum_of(line), Some(expected), "{line}");
        }
    }
}

/// From the counts to the reads: the table of `fit`, in both layouts.
#[test]
fn the_tables_of_fit_are_read() {
    let (profile, fit) = (scratch("profile"), scratch("fit"));
    let input = fixture("simulated.sam");
    let reference = fixture("simulated.fa");
    let (code, _, stderr) = run(&["profile", "-i", &input, "-r", &reference, "-o", &profile]);
    assert_eq!(code, 0, "{stderr}");
    let (code, _, stderr) = run(&[
        "fit",
        "-i",
        &format!("{profile}/damageprofiler-rs.json"),
        "-o",
        &fit,
        "--mcmc",
        "--iter",
        "2000",
        "--burn",
        "500",
        "--adjust",
        "2",
        "--emit",
        "mapdamage-2.2.3",
    ]);
    assert_eq!(code, 0, "{stderr}");
    let (own, said) = rescaled(&input, &format!("{fit}/correction.tsv"), &[]);
    let csv = format!("{fit}/compat/mapdamage/results_simulated/Stats_out_MCMC_correct_prob.csv");
    let (theirs, _) = rescaled(&input, &csv, &[]);
    assert!(said.contains("2000 of 2000 records rescaled"), "{said}");
    let mut changed = 0;
    for (own, theirs) in own.iter().zip(&theirs) {
        assert_eq!(column(own, 10), column(theirs, 10));
        // correction.tsv has six digits.
        let (own, theirs) = (sum_of(own).unwrap(), sum_of(theirs).unwrap());
        assert!((own - theirs).abs() < 3e-5, "{own} {theirs}");
        changed += usize::from(own > 0.1);
    }
    assert!(changed > 500, "{changed}");
}

#[test]
fn every_format_and_number_of_threads_gives_the_same_reads() {
    let table = fixture("rescale.csv");
    let (expected, _) = rescaled(&fixture("basic.sam"), &table, &[]);
    assert!(expected.iter().any(|line| sum_of(line) > Some(0.0)));
    let fasta = fixture("ref1.fa");
    for input in ["bam/basic.sam.gz", "cram/basic.v30.cram"] {
        let (reads, _) = rescaled(&fixture(input), &table, &["-r", &fasta]);
        for (ours, expected) in reads.iter().zip(&expected) {
            assert_eq!(column(ours, 10), column(expected, 10), "{input}");
            assert_eq!(sum_of(ours), sum_of(expected), "{input}");
        }
        assert_eq!(reads.len(), expected.len());
    }
    let input = fixture("simulated.sam");
    let (expected, _) = rescaled(&input, &table, &[]);
    for (threads, name) in [
        ("1", "a.bam"),
        ("4", "b.bam"),
        ("3", "c.sam"),
        ("2", "d.cram"),
    ] {
        let output = scratch(name);
        let reference = fixture("simulated.fa");
        let arguments = ["-i", &input, "--correction", &table, "-r", &reference];
        let (code, _, stderr) =
            run(&[&["rescale", "-o", &output, "-@", threads], &arguments[..]].concat());
        assert_eq!(code, 0, "{stderr}");
        // `score` passes the reads on as they are.
        let (code, stdout, stderr) = run(&[
            "score",
            "-i",
            &output,
            "-r",
            &reference,
            "-o",
            "-",
            "--output-format",
            "sam",
            "--no-tag",
        ]);
        assert_eq!(code, 0, "{stderr}");
        let text = String::from_utf8(stdout).expect("text");
        assert!(
            text.contains(" rescale -o "),
            "the program is in the header"
        );
        assert_eq!(reads_of(&text), expected, "{name}");
    }
}

/// Reads of which nothing can be said stay as they were.
#[test]
fn reads_without_an_alignment_are_passed_on() {
    let reads = "\
unmapped\t4\t*\t0\t0\t*\t*\t0\t0\tACG\tIII\tMR:f:0.5
no_cigar\t0\ta\t1\t9\t*\t*\t0\t0\tACG\tIII\tXX:i:1
no_bases\t256\ta\t1\t9\t3M\t*\t0\t0\t*\t*
no_scores\t0\ta\t1\t9\t3M\t*\t0\t0\tACG\t*\tMD:Z:3
wrong_tag\t0\ta\t1\t9\t3M\t*\t0\t0\tACG\tIII\tMD:Z:1
";
    let input = scratch("unaligned.sam");
    fs::write(&input, format!("@SQ\tSN:a\tLN:9\n{reads}")).expect("written");
    for compat in [&[][..], &COMPAT] {
        let (ours, said) = rescaled(&input, &fixture("rescale.csv"), compat);
        assert_eq!(ours, reads_of(reads));
        for text in [
            "0 of 5 records rescaled, 0 bases",
            "1 left as they were: not mapped",
            "2 left as they were: no bases or no CIGAR string",
            "1 left as they were: no base qualities",
            "1 left as they were: an MD tag that does not fit the read",
        ] {
            assert!(said.contains(text), "{text}: {said}");
        }
    }
}

/// Tags that give other bases than the reference are counted, and the bases
/// of the reference are taken.
#[test]
fn the_reference_wins_over_md_tags() {
    let original = fs::read_to_string(fixture("basic_chrT.sam")).expect("the fixture");
    let wrong = scratch("wrong_md.sam");
    fs::write(&wrong, original.replacen("MD:Z:68", "MD:Z:0C67", 1)).expect("written");
    let (fasta, table) = (fixture("chrT.fa"), fixture("rescale.csv"));
    let warning = "warning: 1 with an MD tag that gives other bases than the reference";
    let more = ["-r", &fasta, "-@", "3"];
    let (right, said) = rescaled(&fixture("basic_chrT.sam"), &table, &more);
    assert!(!said.contains("warning"), "{said}");
    let (wrong, said) = rescaled(&wrong, &table, &more);
    assert!(said.contains(warning), "{said}");
    let scores = |reads: &[String]| -> Vec<String> {
        reads
            .iter()
            .map(|line| column(line, 10).to_owned())
            .collect()
    };
    assert_eq!(scores(&right), scores(&wrong));
}

#[test]
fn what_makes_no_sense_is_refused() {
    let input = scratch("refused.sam");
    fs::copy(fixture("basic.sam"), &input).expect("a copy");
    let output = scratch("refused.bam");
    fs::write(&output, "something").expect("a file");
    let table = scratch("refused.csv");
    fs::copy(fixture("rescale.csv"), &table).expect("a copy");
    let empty = scratch("empty.csv");
    fs::write(&empty, "").expect("a file");
    let done = scratch("done.sam");
    let reads = rescaled(&input, &table, &[]).0.join("\n");
    fs::write(&done, format!("@SQ\tSN:ref1\tLN:400\n{reads}\n")).expect("a file");
    let (no_md, other) = (fixture("basic_chrT_no_md.sam"), fixture("chrT.fa"));
    // Input, table, output, more options, exit code, part of the message.
    type Refused<'a> = (&'a str, &'a str, &'a str, &'a [&'a str], i32, &'a str);
    let cases: [Refused<'_>; 8] = [
        (&input, &table, "x.txt", &[][..], 1, "--output-format"),
        (&input, &table, "x.cram", &[], 1, "--reference"),
        (
            &input,
            &table,
            &table,
            &["--output-format", "sam"],
            1,
            "the same file",
        ),
        (&input, &table, &input, &[], 2, "is the input"),
        (&input, &empty, &output, &[], 2, "the first line"),
        (&input, "/nonexistent", &output, &[], 2, "/nonexistent: "),
        (
            &input,
            &table,
            &output,
            &["-r", &other],
            2,
            "the reference does not fit the input",
        ),
        (&input, &table, "/nonexistent/x.bam", &[], 2, "cannot write"),
    ];
    for (input, table, output, more, code, why) in cases {
        let arguments = ["rescale", "-i", input, "--correction", table, "-o", output];
        let (exit, _, stderr) = run(&[&arguments[..], more].concat());
        assert_eq!(exit, code, "{output} {more:?}: {stderr}");
        assert!(stderr.contains(why), "{output} {more:?}: {stderr}");
    }
    assert_eq!(fs::read(&output).unwrap(), b"something");
    assert_eq!(
        fs::read(&input).unwrap(),
        fs::read(fixture("basic.sam")).unwrap()
    );
    assert_eq!(
        fs::read(&table).unwrap(),
        fs::read(fixture("rescale.csv")).unwrap()
    );
    // Found on the way.
    for (input, why) in [(&no_md, "has no MD tag"), (&done, "rescaled already")] {
        for compat in [&[][..], &COMPAT] {
            let arguments = ["rescale", "-i", input, "--correction", &table];
            let more = ["-o", "-", "--output-format", "sam"];
            let (exit, _, stderr) = run(&[&arguments[..], &more, compat].concat());
            assert_eq!(exit, 2, "{stderr}");
            assert!(stderr.contains(why), "{stderr}");
        }
    }
}
