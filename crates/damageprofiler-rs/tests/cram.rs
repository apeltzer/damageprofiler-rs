//! CRAM input to both commands.
//!
//! That a CRAM file gives the records of the SAM file it was written from is
//! tested in the library (`damageprofiler-core/tests/cram_reads_fixtures.rs`).
//! Here it is the commands: a run on a CRAM file has to leave the files, the
//! messages and the exit code of the run on the SAM file, with any options
//! and any number of threads, and what is wrong with a CRAM file or its
//! reference has to be said so that it can be put right.
//!
//! A CRAM file does not keep the `MD` and `NM` tags that follow from the
//! reference, so the SAM file to compare with is the fixture without them,
//! unless the program that wrote the CRAM file kept them.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use assert_cmd::Command;

const COMMANDS: [&str; 2] = ["profile", "legacy"];

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures")
        .join(name)
        .canonicalize()
        .unwrap_or_else(|error| panic!("{name}: {error}"))
}

/// A fresh directory for one test.
fn scratch(test: &str) -> PathBuf {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("cram")
        .join(test);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old directory removed");
    }
    fs::create_dir_all(&directory).expect("directory");
    directory
}

/// A SAM fixture without its `MD` and `NM` tags.
fn without_md(name: &str) -> Vec<u8> {
    let text = fs::read_to_string(fixture(name)).expect("a text fixture");
    let mut stripped = String::new();
    for line in text.lines() {
        let fields: Vec<&str> = line
            .split('\t')
            .enumerate()
            .filter(|(index, field)| {
                line.starts_with('@')
                    || *index < 11
                    || !(field.starts_with("MD:Z:") || field.starts_with("NM:i:"))
            })
            .map(|(_, field)| field)
            .collect();
        stripped.push_str(&fields.join("\t"));
        stripped.push('\n');
    }
    stripped.into_bytes()
}

/// What a run left behind: exit code, standard error and files.
#[derive(Debug, PartialEq, Eq)]
struct Outcome {
    code: Option<i32>,
    stderr: String,
    files: BTreeMap<String, String>,
}

impl Outcome {
    fn is_input_error(&self, message: &str, what: &str) {
        assert_eq!(self.code, Some(2), "{what}: {}", self.stderr);
        assert!(self.stderr.contains("error: "), "{what}: {}", self.stderr);
        assert!(self.stderr.contains(message), "{what}: {}", self.stderr);
        assert!(self.files.is_empty(), "{what}: output was written");
    }
}

/// Runs a command in a directory of its own on `content`, which is put there
/// as `reads`: the name of the input is in the output, and so is the same for
/// every format. The format is told by the content.
fn run(command: &str, directory: &Path, content: &[u8], more: &[&str]) -> Outcome {
    fs::create_dir_all(directory).expect("directory");
    fs::write(directory.join("reads"), content).expect("input written");
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .current_dir(directory)
        .args([command, "-i", "reads", "-o", "out"])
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
            } else {
                let name = path.strip_prefix(directory).expect("a path below");
                // The PDF files of `legacy` are no text.
                let text = String::from_utf8_lossy(&fs::read(&path).expect("a file")).into_owned();
                files.insert(name.to_string_lossy().into_owned(), text);
            }
        }
    }
    Outcome {
        code: output.status.code(),
        stderr: String::from_utf8_lossy(&output.stderr).into_owned(),
        files,
    }
}

fn reference(fasta: &str) -> String {
    fixture(fasta).to_string_lossy().into_owned()
}

/// A CRAM file, the SAM fixture it was written from, whether its writer kept
/// `MD` and `NM`, and the FASTA file.
const FILES: [(&str, &str, bool, &str); 20] = [
    ("basic.v30", "basic", false, "ref1.fa"),
    ("basic.v31.archive", "basic", false, "ref1.fa"),
    ("basic.slices", "basic", false, "ref1.fa"),
    ("basic.store_md", "basic", true, "ref1.fa"),
    ("flags", "flags", false, "ref1.fa"),
    ("indels", "indels", false, "ref1.fa"),
    ("softclip", "softclip", false, "ref1.fa"),
    ("qualities.v31.archive", "qualities", false, "ref1.fa"),
    ("gi", "gi", false, "gi.fa"),
    ("no_md_masked", "no_md_masked", false, "masked.fa"),
    ("two_refs", "two_refs", false, "two_refs.fa"),
    ("two_refs.one_slice", "two_refs", false, "two_refs.fa"),
    ("beyond_ends.one_slice", "beyond_ends", false, "two_refs.fa"),
    ("pairs", "pairs", false, "two_refs.fa"),
    // Other programs. Picard 2 keeps the tags; the files of Picard 2.18.9
    // and cramtools have slices that the library does not read as they are.
    ("others/basic.picard-2.27.4", "basic", true, "ref1.fa"),
    (
        "others/two_refs.picard-2.18.9",
        "two_refs",
        true,
        "two_refs.fa",
    ),
    (
        "others/beyond_ends.picard-2.18.9",
        "beyond_ends",
        false,
        "two_refs.fa",
    ),
    ("others/pairs.cramtools", "pairs", false, "two_refs.fa"),
    ("others/pairs.picard-3.5.0", "pairs", false, "two_refs.fa"),
    (
        "others/qualities.scramble-3.1-all",
        "qualities",
        false,
        "ref1.fa",
    ),
];

fn sam_of(name: &str, keeps_md: bool) -> Vec<u8> {
    if keeps_md {
        fs::read(fixture(&format!("{name}.sam"))).expect("a fixture")
    } else {
        without_md(&format!("{name}.sam"))
    }
}

/// Both commands leave the same files and say the same on a CRAM file as on
/// the SAM file, with one thread and with several.
#[test]
fn a_cram_file_gives_what_the_sam_file_gives() {
    let directory = scratch("equal");
    let mut counted = 0;
    for (cram, sam, keeps_md, fasta) in FILES {
        let case = directory.join(cram.replace('/', "-"));
        let from_cram = fs::read(fixture(&format!("cram/{cram}.cram"))).expect("a fixture");
        let from_sam = sam_of(sam, keeps_md);
        let fasta = reference(fasta);
        for command in COMMANDS {
            let expected = run(command, &case.join("sam"), &from_sam, &["-r", &fasta]);
            assert_eq!(
                expected.code,
                Some(0),
                "{command} {sam}: {}",
                expected.stderr
            );
            assert!(expected.files.len() >= 6, "{command} {sam}");
            for threads in ["1", "2", "16"] {
                let found = run(
                    command,
                    &case.join(format!("cram-{threads}")),
                    &from_cram,
                    &["-r", &fasta, "--threads", threads],
                );
                assert_eq!(found, expected, "{command} {cram}, {threads} threads");
            }
            counted += usize::from(expected.stderr.contains("60 "));
        }
    }
    // The runs counted reads: those on the 60 reads of `basic` say so.
    assert!(counted >= 10, "{counted}");
}

/// The options that choose reads choose the same ones from a CRAM file: by
/// group, the first so many, a share of them.
#[test]
fn options_choose_the_same_reads_from_a_cram_file() {
    let directory = scratch("options");
    for (cram, sam, fasta, options) in [
        (
            "two_refs",
            "two_refs",
            "two_refs.fa",
            &["--by", "reference"][..],
        ),
        ("basic.slices", "basic", "ref1.fa", &["--max-reads", "23"]),
        (
            "basic.slices",
            "basic",
            "ref1.fa",
            &["--subsample", "0.4", "--seed", "7"],
        ),
        (
            "basic.v31.archive",
            "basic",
            "ref1.fa",
            &["--subsample", "0.5", "--max-reads", "11", "--window", "9"],
        ),
        (
            "others/pairs.cramtools",
            "pairs",
            "two_refs.fa",
            &["--subsample", "0.5"],
        ),
    ] {
        let case = directory.join(format!("{}-{}", cram.replace('/', "-"), options.join("")));
        let fasta = reference(fasta);
        let mut arguments = vec!["-r", &fasta];
        arguments.extend_from_slice(options);
        let from_cram = fs::read(fixture(&format!("cram/{cram}.cram"))).expect("a fixture");
        let expected = run(
            "profile",
            &case.join("sam"),
            &without_md(&format!("{sam}.sam")),
            &arguments,
        );
        assert_eq!(
            expected.code,
            Some(0),
            "{sam} {options:?}: {}",
            expected.stderr
        );
        for threads in ["1", "3"] {
            let mut arguments = arguments.clone();
            arguments.extend_from_slice(&["--threads", threads]);
            let found = run(
                "profile",
                &case.join(format!("cram-{threads}")),
                &from_cram,
                &arguments,
            );
            assert_eq!(found, expected, "{cram} {options:?}, {threads} threads");
        }
    }
    // The species of the Java tool's command line.
    let fasta = reference("two_refs.fa");
    let arguments = ["-r", &fasta, "-s", "ref1"];
    let case = directory.join("species");
    let expected = run(
        "legacy",
        &case.join("sam"),
        &without_md("two_refs.sam"),
        &arguments,
    );
    assert_eq!(expected.code, Some(0), "{}", expected.stderr);
    assert!(expected.files.keys().any(|name| name.contains("ref1")));
    let from_cram = fs::read(fixture("cram/two_refs.one_slice.cram")).expect("a fixture");
    assert_eq!(
        run("legacy", &case.join("cram"), &from_cram, &arguments),
        expected
    );
}

/// A CRAM file from standard input.
#[test]
fn a_cram_file_from_standard_input() {
    let directory = scratch("stdin");
    let fasta = reference("ref1.fa");
    let content = fs::read(fixture("cram/basic.v31.cram")).expect("a fixture");
    let from_file = run(
        "profile",
        &directory.join("file"),
        &content,
        &["-r", &fasta],
    );
    assert_eq!(from_file.code, Some(0), "{}", from_file.stderr);
    let out = directory.join("piped");
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .args(["profile", "-i", "-", "-r", &fasta, "-o"])
        .arg(&out)
        .write_stdin(content)
        .output()
        .expect("the command runs");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    for table in [
        "counts.tsv",
        "frequencies.tsv",
        "lengths.tsv",
        "composition.tsv",
    ] {
        assert_eq!(
            fs::read_to_string(out.join(table)).expect("a table"),
            from_file.files[&format!("out/{table}")],
            "{table}"
        );
    }
}

/// Without the reference a CRAM file cannot be read, and with another one it
/// must not be: the message says which of the two it is, and what to give.
#[test]
fn a_reference_that_is_missing_or_another() {
    let directory = scratch("reference");
    let content = fs::read(fixture("cram/basic.v30.cram")).expect("a fixture");
    let give = "Give the FASTA file that the reads were mapped to with -r/--reference";
    let has_to_be = "The file given with -r/--reference has to be the FASTA file that the reads \
                     were mapped to";
    // The sequence of the reads under its name, with one base changed.
    let fasta = fs::read_to_string(fixture("ref1.fa")).expect("a fixture");
    let (name, bases) = fasta.split_once('\n').expect("a name line");
    let changed = match &bases[..1] {
        "A" => "C",
        _ => "A",
    };
    let other_bases = directory.join("other_bases.fa");
    fs::write(&other_bases, format!("{name}\n{changed}{}", &bases[1..])).expect("a file");
    let other_bases = other_bases.to_string_lossy().into_owned();
    let other_sequences = reference("gi.fa");
    // Reads on two sequences, in a slice for each, and a reference with the
    // first of them.
    let two_refs = fs::read(fixture("cram/two_refs.cram")).expect("a fixture");
    let one_of_two = reference("ref1.fa");
    for command in COMMANDS {
        let case = directory.join(command);
        let none = run(command, &case.join("none"), &content, &[]);
        none.is_input_error(
            "reads: cannot read record 1: the CRAM file stores its reads as differences from \
             the reference, and no reference was given",
            command,
        );
        assert!(none.stderr.contains(give), "{command}: {}", none.stderr);

        // A reference that has none of the sequences is caught before a read
        // is looked at, for any format.
        let other = run(
            command,
            &case.join("sequences"),
            &content,
            &["-r", &other_sequences],
        );
        other.is_input_error(
            "the reference does not fit the input: the reference has none of the 1 sequences \
             of the input's header (the first is ref1)",
            command,
        );
        // One that has some of them is not: reads with `MD` tags can do
        // without the others. The reads of a CRAM file cannot.
        let some = run(command, &case.join("some"), &two_refs, &["-r", &one_of_two]);
        some.is_input_error(
            "reads: cannot read record 7: the CRAM file stores its reads as differences from \
             the reference sequence gi|15826865|ref|NC_002677.1|, which the reference that was \
             given does not have",
            command,
        );
        assert!(
            some.stderr.contains(has_to_be),
            "{command}: {}",
            some.stderr
        );

        let other = run(
            command,
            &case.join("bases"),
            &content,
            &["-r", &other_bases],
        );
        other.is_input_error(
            "reads: cannot read record 1: the reference that was given is not the one the CRAM \
             file was written with: the bases of ref1 from position 1 to ",
            command,
        );
        assert!(
            other.stderr.contains(has_to_be),
            "{command}: {}",
            other.stderr
        );
    }
}

/// A record outside the share of `--subsample` is not looked at, but its
/// container has to be unpacked for its name all the same. A container that
/// cannot be unpacked is the error that it is without the option, however few
/// reads are asked for: it is not a container without reads of the share.
#[test]
fn a_share_of_a_file_that_cannot_be_unpacked() {
    let directory = scratch("share");
    let content = fs::read(fixture("cram/basic.v30.cram")).expect("a fixture");
    let message = "reads: cannot read record 1: the CRAM file stores its reads as differences \
                   from the reference, and no reference was given";
    for threads in ["1", "3"] {
        for fraction in ["0.5", "0.000001"] {
            let outcome = run(
                "profile",
                &directory.join(format!("{threads}-{fraction}")),
                &content,
                &["--subsample", fraction, "--threads", threads],
            );
            outcome.is_input_error(message, &format!("{threads} threads, {fraction}"));
        }
    }
}

/// A file that holds its reads whole needs no reference to be read. Written
/// with its tags (`no_ref` of samtools), it is counted without one as well;
/// one with the reference inside has no tags, and they are what is asked for.
#[test]
fn files_that_hold_their_bases() {
    let directory = scratch("whole");
    let basic = fs::read(fixture("basic.sam")).expect("a fixture");
    let no_ref = fs::read(fixture("cram/basic.no_ref.cram")).expect("a fixture");
    let embedded = fs::read(fixture("cram/basic.embedded.cram")).expect("a fixture");
    let fasta = reference("ref1.fa");
    for command in COMMANDS {
        let case = directory.join(command);
        let expected = run(command, &case.join("sam"), &basic, &[]);
        assert_eq!(expected.code, Some(0), "{command}: {}", expected.stderr);
        assert_eq!(
            run(command, &case.join("no_ref"), &no_ref, &[]),
            expected,
            "{command}"
        );

        let without = run(command, &case.join("embedded"), &embedded, &[]);
        assert_eq!(without.code, Some(2), "{command}: {}", without.stderr);
        assert!(
            without.stderr.contains("MD tag"),
            "{command}: {}",
            without.stderr
        );
        assert!(without.files.is_empty(), "{command}");
        let expected = run(
            command,
            &case.join("sam-r"),
            &without_md("basic.sam"),
            &["-r", &fasta],
        );
        let with = run(
            command,
            &case.join("embedded-r"),
            &embedded,
            &["-r", &fasta],
        );
        assert_eq!(with, expected, "{command}");
    }
}

/// A CRAM file that was cut off: inside a container it is an error, wherever
/// the cut falls, and between two containers the reads that are there are
/// counted with a warning, as samtools does it.
#[test]
fn a_cram_file_that_was_cut_off() {
    let directory = scratch("cut");
    // Three containers of 21, 21 and 18 reads, and the container that closes
    // the file, twice: `samtools reheader` adds one to the one that is there.
    let whole = fs::read(fixture("cram/basic.slices.cram")).expect("a fixture");
    let closing = 38;
    let records = whole.len() - 2 * closing;
    let fasta = reference("ref1.fa");
    for command in COMMANDS {
        let case = directory.join(command);
        let all = run(command, &case.join("whole"), &whole, &["-r", &fasta]);
        assert_eq!(all.code, Some(0), "{command}: {}", all.stderr);
        assert!(
            !all.stderr.contains("end-of-file"),
            "{command}: {}",
            all.stderr
        );

        for cut in [
            6,
            26,
            200,
            records / 2,
            records - 1,
            records + 1,
            records + closing - 1,
        ] {
            let cut_off = run(
                command,
                &case.join(format!("cut-{cut}")),
                &whole[..cut],
                &["-r", &fasta],
            );
            assert_eq!(
                cut_off.code,
                Some(2),
                "{command}, {cut} bytes: {}",
                cut_off.stderr
            );
            assert!(cut_off.files.is_empty(), "{command}, {cut} bytes");
            assert!(
                cut_off.stderr.contains("the input is truncated"),
                "{command}, {cut} bytes: {}",
                cut_off.stderr
            );
        }

        let no_end = run(
            command,
            &case.join("no-end"),
            &whole[..records],
            &["-r", &fasta],
        );
        assert_eq!(no_end.code, Some(0), "{command}: {}", no_end.stderr);
        assert!(
            no_end.stderr.contains(
                "warning: the input does not end with the end-of-file container of a CRAM file. \
                 It was probably cut off"
            ),
            "{command}: {}",
            no_end.stderr
        );
        assert_eq!(no_end.files, all.files, "{command}");
    }
}
