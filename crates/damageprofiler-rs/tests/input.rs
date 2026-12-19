//! What both commands do with input that is unusual or broken.
//!
//! Each case builds its input from a fixture, runs `profile` and `legacy` on it
//! and checks the exit code and the message. The rule behind all of them:
//! an input that cannot be what the user meant is an error with exit code 2
//! and no output, and never a result that looks fine.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Output;

use assert_cmd::Command;

const COMMANDS: [&str; 2] = ["profile", "legacy"];

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures")
        .join(name)
        .canonicalize()
        .unwrap_or_else(|error| panic!("{name}: {error}"))
}

fn text(name: &str) -> String {
    fs::read_to_string(fixture(name)).expect("a text fixture")
}

/// A fresh directory for one test.
fn scratch(test: &str) -> PathBuf {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("input")
        .join(test);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old directory removed");
    }
    fs::create_dir_all(&directory).expect("directory");
    directory
}

struct Run {
    output: Output,
    out: PathBuf,
}

impl Run {
    fn code(&self) -> Option<i32> {
        self.output.status.code()
    }

    fn stderr(&self) -> String {
        String::from_utf8_lossy(&self.output.stderr).into_owned()
    }

    fn files(&self) -> usize {
        fs::read_dir(&self.out).map_or(0, Iterator::count)
    }

    /// Exit code 2, a message that contains `message`, and no output.
    fn is_input_error(&self, message: &str, what: &str) {
        assert_eq!(self.code(), Some(2), "{what}: {}", self.stderr());
        assert!(
            self.stderr().contains("error: "),
            "{what}: {}",
            self.stderr()
        );
        assert!(self.stderr().contains(message), "{what}: {}", self.stderr());
        assert!(!self.out.exists(), "{what}: output was written");
    }
}

/// Runs a command on `input`, with the output in `directory/out-<command>`.
fn run(command: &str, directory: &Path, input: &Path, more: &[&str]) -> Run {
    let out = directory.join(format!("out-{command}"));
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .arg(command)
        .arg("-i")
        .arg(input)
        .arg("-o")
        .arg(&out)
        .args(more)
        .output()
        .expect("the command runs");
    Run { output, out }
}

/// Writes `content` as `name` and runs both commands on it.
fn both(test: &str, name: &str, content: &[u8], more: &[&str]) -> Vec<(&'static str, Run)> {
    let directory = scratch(test);
    let input = directory.join(name);
    fs::write(&input, content).expect("input written");
    COMMANDS
        .into_iter()
        .map(|command| (command, run(command, &directory, &input, more)))
        .collect()
}

/// D-12. The format is recognised by content: a BAM file called `.sam` and a
/// SAM file called `.bam` are read as what they are.
#[test]
fn the_file_name_does_not_decide_the_format() {
    for (name, content) in [
        (
            "really_bam.sam",
            fs::read(fixture("bam/flags.bam")).expect("fixture"),
        ),
        (
            "really_sam.bam",
            fs::read(fixture("flags.sam")).expect("fixture"),
        ),
        (
            "no_extension",
            fs::read(fixture("bam/flags.bam")).expect("fixture"),
        ),
    ] {
        for (command, run) in both(&format!("format-{name}"), name, &content, &[]) {
            assert_eq!(run.code(), Some(0), "{command} {name}: {}", run.stderr());
            assert!(run.files() >= 6, "{command} {name}");
        }
    }
}

/// SAM text compressed with bgzip is read; the tables are those of the plain file.
#[test]
fn bgzip_compressed_sam() {
    let directory = scratch("bgzip");
    for command in COMMANDS {
        let plain = run(
            command,
            &directory.join("plain"),
            &fixture("basic.sam"),
            &[],
        );
        let packed = run(
            command,
            &directory.join("packed"),
            &fixture("bam/basic.sam.gz"),
            &[],
        );
        assert_eq!(packed.code(), Some(0), "{command}: {}", packed.stderr());
        let table = match command {
            "profile" => "counts.tsv",
            _ => "DNA_composition_sample.txt",
        };
        let rows = |run: &Run| -> Vec<String> {
            fs::read_to_string(run.out.join(table))
                .expect("a table")
                .lines()
                .filter(|line| !line.starts_with('#'))
                .map(str::to_owned)
                .collect()
        };
        assert!(rows(&plain).len() > 100, "{command}");
        assert_eq!(rows(&packed), rows(&plain), "{command}");
    }
}

/// gzip that is not BGZF cannot be BAM. The smallest gzip file there is: an
/// empty one.
#[test]
fn gzip_that_is_not_bam() {
    let gzip = [
        0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0x00, 0x03, 0x03, 0x00, 0, 0, 0, 0, 0, 0, 0, 0,
    ];
    for (command, run) in both("gzip", "reads.sam.gz", &gzip, &[]) {
        run.is_input_error("gzip-compressed but not a BAM file", command);
    }
}

/// A CRAM file of a version before 3.0, or of one that is to come, is a valid
/// input that this version cannot read: exit code 3.
#[test]
fn cram_versions_that_are_not_read() {
    // A file of version 2.1 that scramble wrote, and files of version 3.0
    // that say they are of another.
    let of_version = |version: &[u8; 2]| {
        let mut content = fs::read(fixture("cram/basic.v30.cram")).expect("fixture");
        content[4..6].copy_from_slice(version);
        content
    };
    let written = fs::read(fixture("cram/others/basic.scramble-2.1.cram")).expect("fixture");
    for (case, content, name) in [
        ("written", written, "2.1"),
        ("2.1", of_version(b"\x02\x01"), "2.1"),
        ("4.0", of_version(b"\x04\x00"), "4.0"),
    ] {
        for (command, run) in both(&format!("cram-{case}"), "reads.cram", &content, &[]) {
            assert_eq!(run.code(), Some(3), "{command}: {}", run.stderr());
            assert!(
                run.stderr().contains(&format!(
                    "reads.cram: CRAM version {name} is not supported, only 3.0 and 3.1"
                )),
                "{command}: {}",
                run.stderr()
            );
            assert!(!run.out.exists(), "{command}");
        }
    }
    // The first bytes of a CRAM file and nothing else.
    for (command, run) in both("cram-start", "reads.cram", b"CRAM\x03\x01", &[]) {
        run.is_input_error(
            "the input is truncated: it ends in the middle of the header",
            command,
        );
    }
}

/// Files that are something else, under names that promise alignments.
#[test]
fn files_that_are_not_alignments() {
    let fasta = fs::read(fixture("ref1.fa")).expect("fixture");
    let fastq = b"@read1\nACGTACGT\n+\nIIIIIIII\n".to_vec();
    let bytes: Vec<u8> = (0..=255u8).cycle().skip(7).step_by(13).take(300).collect();
    for (name, content, message) in [
        (
            "fasta.bam",
            fasta,
            "neither SAM nor BAM nor CRAM; it looks like a FASTA file",
        ),
        (
            "fastq.sam",
            fastq,
            "neither SAM nor BAM nor CRAM; it looks like a FASTQ file",
        ),
        ("bytes.bam", bytes, "neither SAM nor BAM"),
        (
            "words.sam",
            b"this is not\na table at all\n".to_vec(),
            "neither SAM nor BAM",
        ),
    ] {
        for (command, run) in both(&format!("not-{name}"), name, &content, &[]) {
            run.is_input_error(message, &format!("{command} {name}"));
        }
    }
    // A directory.
    let directory = scratch("not-a-file");
    for command in COMMANDS {
        let run = run(command, &directory, &fixture("bam"), &[]);
        run.is_input_error("it is a directory", command);
    }
}

/// A BAM file cut off at any byte is an error, wherever the cut falls: in the
/// gzip header, in the BAM header, in a record.
#[test]
fn a_truncated_bam_file() {
    let whole = fs::read(fixture("bam/md_shapes.bam")).expect("fixture");
    // The file is one block of data and the 28 bytes that end a BGZF file.
    let data = whole.len() - 28;
    for cut in [1, 2, 9, 17, 18, 40, data / 4, data / 2, data - 30, data - 1] {
        for (command, run) in both(&format!("cut-{cut}"), "cut.bam", &whole[..cut], &[]) {
            assert_eq!(
                run.code(),
                Some(2),
                "{command}, {cut} bytes: {}",
                run.stderr()
            );
            assert!(
                !run.out.exists(),
                "{command}, {cut} bytes: output was written"
            );
        }
    }
    for (command, run) in both("cut-message", "cut.bam", &whole[..data / 2], &[]) {
        run.is_input_error("the input is truncated", command);
    }
    // Nothing but the closing block: an empty file.
    for (command, run) in both("only-the-end", "end.bam", &whole[data..], &[]) {
        run.is_input_error("the input is empty", command);
    }

    // Cut at the end of the data block, nothing is damaged and every record of
    // this file is there. Only the closing block tells that a file was cut;
    // samtools warns then, and so does this tool.
    for (command, run) in both("cut-at-block-end", "cut.bam", &whole[..data], &[]) {
        assert_eq!(run.code(), Some(0), "{command}: {}", run.stderr());
        assert!(
            run.stderr()
                .contains("does not end with the end-of-file block"),
            "{command}"
        );
    }
    for (command, run) in both("not-cut", "whole.bam", &whole, &[]) {
        assert_eq!(run.code(), Some(0), "{command}: {}", run.stderr());
        assert!(
            !run.stderr().contains("end-of-file block"),
            "{command}: {}",
            run.stderr()
        );
    }
}

/// A SAM file whose last line was cut, and one with a read on a sequence that
/// the header does not have.
#[test]
fn broken_sam_records() {
    let basic = text("basic.sam");
    // Cut inside the first fields of the last line: no record any more.
    let last_line = basic.trim_end().rfind('\n').expect("more than one line") + 1;
    let cut = &basic[..last_line + 20];
    for (command, run) in both("sam-cut", "cut.sam", cut.as_bytes(), &[]) {
        run.is_input_error(
            "cut.sam: the input is truncated: it ends in the middle of record 60",
            command,
        );
    }

    // Cut inside the MD tag at the end of the last line: what is left is a
    // record like any other, with a tag that does not fit. Only the missing
    // line feed tells.
    assert!(
        basic.ends_with("MD:Z:21C12C25\n"),
        "the fixture ends in this MD tag"
    );
    let cut = &basic[..basic.len() - 4];
    for (command, run) in both("sam-cut-in-tags", "cut.sam", cut.as_bytes(), &[]) {
        assert!(
            run.stderr()
                .contains("warning: the input does not end with a line feed"),
            "{command}: {}",
            run.stderr()
        );
    }
    for (command, run) in both("sam-whole", "whole.sam", basic.as_bytes(), &[]) {
        assert_eq!(run.code(), Some(0), "{command}");
        assert!(
            !run.stderr().contains("line feed"),
            "{command}: {}",
            run.stderr()
        );
    }

    let elsewhere = basic.replace("\tref1\t", "\tchrElsewhere\t");
    for (command, run) in both(
        "sam-unknown-reference",
        "reads.sam",
        elsewhere.as_bytes(),
        &[],
    ) {
        run.is_input_error(
            "record 1: its reference sequence `chrElsewhere` is not in the header",
            command,
        );
    }
}

/// DamageProfiler issue 39: reference names that are unusual. A comma, a
/// colon, pipes and a name that starts with a digit are names like any other.
#[test]
fn unusual_reference_names() {
    for name in ["chr,1", "HLA-A*01:01", "gi|15826865|ref|NC_002677.1|", "1"] {
        let renamed = text("basic.sam").replace("ref1", name);
        let test = format!("name-{}", name.replace(['|', '*', ':', ','], "_"));
        for (command, run) in both(&test, "reads.sam", renamed.as_bytes(), &[]) {
            assert_eq!(run.code(), Some(0), "{command} {name}: {}", run.stderr());
            if command == "legacy" {
                let table =
                    fs::read_to_string(run.out.join("misincorporation.txt")).expect("table");
                assert!(table.contains(&format!("\n{name}\t3p\t+\t1\t")), "{name}");
            }
        }
    }
}

/// DamageProfiler issue 62, nf-core/eager issues 1125 and 1127: the reference
/// given is not the one the reads were aligned to. `profile` stops; `legacy`
/// warns and goes on, as the Java tool goes on without a word (D-20).
#[test]
fn a_reference_that_does_not_fit() {
    let reference = fixture("chrT.fa");
    let reference = reference.to_str().expect("UTF-8");
    let other = fixture("gi.fa");
    let other = other.to_str().expect("UTF-8");
    for (test, input, fasta, message) in [
        // The header says 500 bases, the FASTA has 400. With and without MD tags.
        (
            "length-md",
            text("basic_chrT.sam").replace("LN:400", "LN:500"),
            reference,
            "sequence chrT has 500 bases according to the header of the input and 400 in the reference",
        ),
        (
            "length-no-md",
            text("basic_chrT_no_md.sam").replace("LN:400", "LN:500"),
            reference,
            "sequence chrT has 500 bases according to the header of the input and 400 in the reference",
        ),
        // The FASTA has another sequence altogether.
        (
            "none-md",
            text("basic_chrT.sam"),
            other,
            "the reference has none of the 1 sequences of the input's header (the first is chrT)",
        ),
    ] {
        let runs = both(
            &format!("reference-{test}"),
            "reads.sam",
            input.as_bytes(),
            &["-r", fasta],
        );
        for (command, run) in runs {
            assert!(
                run.stderr().contains(message),
                "{command} {test}: {}",
                run.stderr()
            );
            match command {
                "profile" => run.is_input_error("the reference does not fit the input", test),
                _ => {
                    assert_eq!(run.code(), Some(0), "{test}: {}", run.stderr());
                    assert!(
                        run.stderr().contains("warning: the reference does not fit"),
                        "{test}"
                    );
                    assert!(
                        run.stderr()
                            .contains("DamageProfiler 1.1 does not check this"),
                        "{test}"
                    );
                }
            }
        }
    }

    // A reference with some of the header's sequences is no mismatch: reads on
    // the others are fine as long as they have MD tags.
    let partial = both(
        "reference-partial",
        "reads.sam",
        text("two_refs.sam").as_bytes(),
        &["-r", other],
    );
    for (command, run) in partial {
        assert_eq!(run.code(), Some(0), "{command}: {}", run.stderr());
        assert!(
            run.stderr()
                .contains("1 of the 2 sequences of the input's header are not in the reference"),
            "{command}: {}",
            run.stderr()
        );
    }
    // The right reference says nothing.
    let fits = both(
        "reference-fits",
        "reads.sam",
        text("basic_chrT.sam").as_bytes(),
        &["-r", reference],
    );
    for (command, run) in fits {
        assert_eq!(run.code(), Some(0), "{command}: {}", run.stderr());
        assert!(
            !run.stderr().contains("reference does not fit"),
            "{command}"
        );
        assert!(!run.stderr().contains("not in the reference"), "{command}");
    }
}

/// A reference file that is missing or is no FASTA file.
#[test]
fn a_reference_that_cannot_be_read() {
    let directory = scratch("reference-unreadable");
    let not_fasta = fixture("bam/flags.bam");
    for command in COMMANDS {
        let missing = run(
            command,
            &directory,
            &fixture("basic.sam"),
            &["-r", "no_such_file.fa"],
        );
        missing.is_input_error("cannot open the reference no_such_file.fa", command);
        let wrong = run(
            command,
            &directory,
            &fixture("basic.sam"),
            &["-r", not_fasta.to_str().expect("UTF-8")],
        );
        wrong.is_input_error("cannot index the reference", command);
    }
}

/// D-12. `profile -i -` reads standard input, SAM or BAM, and gives the tables
/// of the file.
#[test]
fn standard_input() {
    let directory = scratch("stdin");
    let from_file = run(
        "profile",
        &directory.join("file"),
        &fixture("two_refs.sam"),
        &[],
    );
    assert_eq!(from_file.code(), Some(0));
    for name in ["two_refs.sam", "bam/two_refs.bam"] {
        let out = directory.join(format!("out-{}", name.replace('/', "-")));
        let output = Command::cargo_bin("damageprofiler-rs")
            .expect("binary built")
            .args(["profile", "-i", "-", "-o"])
            .arg(&out)
            .pipe_stdin(fixture(name))
            .expect("fixture")
            .output()
            .expect("the command runs");
        assert!(
            output.status.success(),
            "{name}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        for table in [
            "counts.tsv",
            "frequencies.tsv",
            "lengths.tsv",
            "edit_distance.tsv",
            "composition.tsv",
        ] {
            assert_eq!(
                fs::read(out.join(table)).expect("a table"),
                fs::read(from_file.out.join(table)).expect("a table"),
                "{name} {table}"
            );
        }
        let json = fs::read_to_string(out.join("damageprofiler-rs.json")).expect("summary");
        assert!(json.contains("\"input\": \"-\""), "{name}");
    }
    // Nothing on standard input is an empty input.
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .args(["profile", "-i", "-", "-o"])
        .arg(directory.join("out-nothing"))
        .write_stdin("")
        .output()
        .expect("the command runs");
    assert_eq!(output.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&output.stderr).contains("the input is empty"));
}
