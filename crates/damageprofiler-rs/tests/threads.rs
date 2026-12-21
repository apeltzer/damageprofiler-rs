//! The number of threads changes nothing that a run writes or says.
//!
//! Both commands are run with 1, 2 and 16 threads on 20,000 made-up reads, and
//! every output file, standard error and the exit code have to be equal. The
//! reads are made by the generator of the library's tests, which also checks
//! the counting itself in the same way and on BAM files
//! (`damageprofiler-core/tests/threads_do_not_change_the_result.rs`); here the
//! point is that the option reaches the counting and that messages and files
//! of the program do not depend on it.

#[path = "../../damageprofiler-core/tests/common/many_reads.rs"]
mod many_reads;

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use assert_cmd::Command;

const THREADS: [&str; 3] = ["1", "2", "16"];

/// A fresh directory for one test.
fn scratch(test: &str) -> PathBuf {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("threads")
        .join(test);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old directory removed");
    }
    fs::create_dir_all(&directory).expect("directory");
    directory
}

/// Every file under `directory`, by its path from there.
fn tree(directory: &Path) -> BTreeMap<String, Vec<u8>> {
    let mut files = BTreeMap::new();
    let mut pending = vec![directory.to_owned()];
    while let Some(next) = pending.pop() {
        let Ok(entries) = fs::read_dir(&next) else {
            continue;
        };
        for entry in entries {
            let path = entry.expect("an entry").path();
            if path.is_dir() {
                pending.push(path);
            } else {
                let name = path
                    .strip_prefix(directory)
                    .expect("a path below the directory")
                    .to_string_lossy()
                    .into_owned();
                files.insert(name, fs::read(&path).expect("a file"));
            }
        }
    }
    files
}

/// What a run left behind: exit code, standard error and files.
#[derive(Debug, PartialEq, Eq)]
struct Outcome {
    code: Option<i32>,
    stderr: String,
    files: BTreeMap<String, Vec<u8>>,
}

/// Runs a command in `directory` with the given number of threads. The output
/// folder is named after the thread count, and that name is taken out of the
/// messages.
fn run(
    directory: &Path,
    command: &str,
    arguments: &[&str],
    threads: &str,
    stdin: Option<&Path>,
) -> Outcome {
    let out = format!("out-{command}-{threads}");
    // An earlier run of the same test may have written there.
    let _ = fs::remove_dir_all(directory.join(&out));
    let mut program = Command::cargo_bin("damageprofiler-rs").expect("binary built");
    program
        .current_dir(directory)
        .arg(command)
        .args(arguments)
        .args(["-o", &out, "--threads", threads]);
    if let Some(stdin) = stdin {
        program.pipe_stdin(stdin).expect("the input file");
    }
    let output = program.output().expect("the program runs");
    Outcome {
        code: output.status.code(),
        stderr: String::from_utf8_lossy(&output.stderr).replace(&out, "OUT"),
        files: tree(&directory.join(&out)),
    }
}

/// Runs a command with each number of threads and gives the outcome, which
/// has to be the same for all.
fn same_for_all(
    directory: &Path,
    command: &str,
    arguments: &[&str],
    stdin: Option<&Path>,
) -> Outcome {
    let expected = run(directory, command, arguments, THREADS[0], stdin);
    for threads in &THREADS[1..] {
        let found = run(directory, command, arguments, threads, stdin);
        assert_eq!(
            found.code, expected.code,
            "{command} {arguments:?}, {threads} threads"
        );
        assert_eq!(
            found.stderr, expected.stderr,
            "{command} {arguments:?}, {threads} threads"
        );
        let names = |outcome: &Outcome| outcome.files.keys().cloned().collect::<Vec<_>>();
        assert_eq!(
            names(&found),
            names(&expected),
            "{command} {arguments:?}, {threads} threads"
        );
        for (name, content) in &expected.files {
            assert!(
                found.files[name] == *content,
                "{command} {arguments:?}, {threads} threads: {name} differs"
            );
        }
    }
    expected
}

fn many() -> Vec<String> {
    many_reads::records(20_000)
}

/// With several threads, the first records of a BAM file are looked at before
/// the run, to divide the threads. A stream that is given by a name must not
/// be looked into: what is read from it is gone.
#[test]
#[cfg(unix)]
fn a_stream_given_by_name_is_read_from_its_first_byte() {
    use std::process::{Command, Stdio};

    let directory = scratch("named-stream");
    let bam = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/regions/reads.bam");
    let bam = bam.to_str().expect("a path in UTF-8");
    for command in ["profile", "legacy"] {
        let from_file = run(&directory, command, &["-i", bam], "4", None);
        assert_eq!(from_file.code, Some(0), "{}", from_file.stderr);
        // The summaries, the plots and the report name the input, and so do
        // lines at the top of the tables of `legacy`.
        let tables = |outcome: &Outcome| {
            let tables: BTreeMap<String, String> = outcome
                .files
                .iter()
                .filter(|(name, _)| {
                    !name.ends_with(".json")
                        && !name.ends_with(".svg")
                        && !name.ends_with(".pdf")
                        && !name.ends_with(".html")
                })
                .map(|(name, content)| {
                    let lines = String::from_utf8_lossy(content)
                        .lines()
                        .filter(|line| {
                            !line.starts_with("# using mapped file")
                                && !line.starts_with("# Sample ID")
                                && !line.starts_with("#Edit distances for file")
                        })
                        .collect::<Vec<_>>()
                        .join("\n");
                    (name.clone(), lines)
                })
                .collect();
            assert!(tables.len() >= 5, "{:?}", tables.keys());
            let lines: usize = tables.values().map(|table| table.lines().count()).sum();
            assert!(lines > 100, "{lines} lines");
            tables
        };

        // Standard input as a pipe.
        let piped = run(
            &directory,
            command,
            &["-i", "/dev/stdin"],
            "4",
            Some(Path::new(bam)),
        );
        assert_eq!(piped.code, Some(0), "{command}: {}", piped.stderr);
        assert!(tables(&piped) == tables(&from_file), "{command}, a pipe");

        // Standard input as the file itself, as after `< reads.bam`. On some
        // systems `/dev/stdin` is then the very handle that the program got,
        // and what is read from one is read from the other.
        let out = format!("out-{command}-redirected");
        let status = Command::new(env!("CARGO_BIN_EXE_damageprofiler-rs"))
            .current_dir(&directory)
            .args([command, "-i", "/dev/stdin", "-o", &out, "--threads", "4"])
            .stdin(Stdio::from(fs::File::open(bam).expect("the input file")))
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .status()
            .expect("the program runs");
        assert_eq!(status.code(), Some(0), "{command}, redirected");
        let redirected = Outcome {
            code: status.code(),
            stderr: String::new(),
            files: tree(&directory.join(&out)),
        };
        assert!(
            tables(&redirected) == tables(&from_file),
            "{command}, redirected"
        );
    }
}

#[test]
fn files_and_messages_are_the_same() {
    let directory = scratch("same");
    fs::write(directory.join("many.sam"), many_reads::sam(&many())).expect("file written");

    let legacy = same_for_all(&directory, "legacy", &["-i", "many.sam"], None);
    assert_eq!(legacy.code, Some(0), "{}", legacy.stderr);
    // Ten tables and eight plots.
    assert_eq!(legacy.files.len(), 18);
    assert!(
        legacy.stderr.contains("20000 reads counted"),
        "{}",
        legacy.stderr
    );

    let species = same_for_all(
        &directory,
        "legacy",
        &["-i", "many.sam", "-s", "chrB,chrA", "-only_merged"],
        None,
    );
    assert_eq!(species.code, Some(0), "{}", species.stderr);
    // Ten tables and eight plots of each name, and the summary of both.
    assert_eq!(species.files.len(), 37);
    assert!(species.files.contains_key("many.sam_summary.pdf"));

    let profile = same_for_all(&directory, "profile", &["-i", "many.sam"], None);
    assert_eq!(profile.code, Some(0), "{}", profile.stderr);
    assert_eq!(profile.files.len(), 13);
    assert!(
        profile.stderr.contains("of 20000 records counted"),
        "{}",
        profile.stderr
    );

    let groups = same_for_all(
        &directory,
        "profile",
        &["-i", "many.sam", "--by", "reference"],
        None,
    );
    assert_eq!(groups.code, Some(0), "{}", groups.stderr);
    assert_eq!(groups.files.len(), 13);
    assert!(
        groups.stderr.contains("2 groups by reference"),
        "{}",
        groups.stderr
    );
    // More rows in the tables, and the same counts of all reads.
    assert!(groups.files["counts.tsv"].len() > 2 * profile.files["counts.tsv"].len());
    assert!(groups.files["counts.tsv"].starts_with(&profile.files["counts.tsv"]));

    // A share of the reads, and of those the first so many: the same reads
    // for any number of threads, from a file and from standard input, which
    // is then not read to its end.
    let fewer = ["--subsample", "0.3", "--seed", "2", "--max-reads", "1500"];
    let from_file = [&["-i", "many.sam", "--by", "reference"], &fewer[..]].concat();
    let sampled = same_for_all(&directory, "profile", &from_file, None);
    assert_eq!(sampled.code, Some(0), "{}", sampled.stderr);
    assert!(
        sampled.stderr.contains("1500 of ") && sampled.stderr.contains("stopped at 1500 reads"),
        "{}",
        sampled.stderr
    );
    let from_stdin = [&["-i", "-", "--by", "reference"], &fewer[..]].concat();
    let sampled_piped = same_for_all(
        &directory,
        "profile",
        &from_stdin,
        Some(&directory.join("many.sam")),
    );
    assert_eq!(sampled_piped.code, Some(0), "{}", sampled_piped.stderr);
    for name in ["strata.tsv", "counts.tsv", "lengths.tsv", "identity.tsv"] {
        assert!(sampled_piped.files[name] == sampled.files[name], "{name}");
    }

    // From standard input, where the end of the input cannot be looked up.
    let piped = same_for_all(
        &directory,
        "profile",
        &["-i", "-"],
        Some(&directory.join("many.sam")),
    );
    assert_eq!(piped.code, Some(0), "{}", piped.stderr);
    for name in [
        "counts.tsv",
        "lengths.tsv",
        "edit_distance.tsv",
        "identity.tsv",
        "strata.tsv",
        "composition.tsv",
    ] {
        assert!(piped.files[name] == profile.files[name], "{name}");
    }

    // The tables of mapDamage, from a file and from standard input; those of
    // the tool itself do not change with them.
    let emit = ["--emit", "mapdamage-2.2.3"];
    let tables = same_for_all(
        &directory,
        "profile",
        &[&["-i", "many.sam"], &emit[..]].concat(),
        None,
    );
    assert_eq!(tables.code, Some(0), "{}", tables.stderr);
    assert_eq!(tables.files.len(), 17);
    for (name, content) in &profile.files {
        assert!(tables.files[name] == *content, "{name}");
    }
    let tables_piped = same_for_all(
        &directory,
        "profile",
        &[&["-i", "-"], &emit[..]].concat(),
        Some(&directory.join("many.sam")),
    );
    assert_eq!(tables_piped.code, Some(0), "{}", tables_piped.stderr);
    for name in [
        "misincorporation.txt",
        "lgdistribution.txt",
        "5pCtoT_freq.txt",
        "3pGtoA_freq.txt",
    ] {
        let from_file = &tables.files[&format!("compat/mapdamage/results_many/{name}")];
        let from_stdin = &tables_piped.files[&format!("compat/mapdamage/results_stdin/{name}")];
        // The second line names the input.
        let named =
            |text: &[u8]| String::from_utf8_lossy(text).replace("file many.sam and", "file - and");
        assert_eq!(named(from_file), named(from_stdin), "{name}");
    }
}

#[test]
fn skipped_reads_and_errors_are_reported_the_same() {
    let directory = scratch("errors");
    let mut lines = many();
    // The names of the spoiled reads that `profile` gets to: it leaves out a
    // duplicate before it looks at its MD tag.
    let mut spoiled = Vec::new();
    for (index, line) in lines.iter_mut().enumerate() {
        if index % 487 == 100 {
            *line = many_reads::with_field(line, 12, "MD:Z:7");
            spoiled.extend(many_reads::counted_name(line).map(str::to_owned));
        }
    }
    fs::write(directory.join("unusable_md.sam"), many_reads::sam(&lines)).expect("file written");

    // `profile` skips the reads and names the first ten, in the order of the input.
    let profile = same_for_all(&directory, "profile", &["-i", "unusable_md.sam"], None);
    assert_eq!(profile.code, Some(0), "{}", profile.stderr);
    let named: Vec<usize> = spoiled[..10]
        .iter()
        .map(|name| {
            profile
                .stderr
                .find(&format!("    {name}:"))
                .unwrap_or_else(|| panic!("{name} is missing: {}", profile.stderr))
        })
        .collect();
    assert!(named.is_sorted(), "{}", profile.stderr);
    assert!(!profile.stderr.contains(&format!("    {}:", spoiled[10])));
    assert!(
        profile
            .stderr
            .contains(&format!("... and {} more", spoiled.len() - 10)),
        "{}",
        profile.stderr
    );

    // `legacy` stops at the first, as the Java tool does, and writes nothing.
    let legacy = same_for_all(&directory, "legacy", &["-i", "unusable_md.sam"], None);
    assert_eq!(legacy.code, Some(2), "{}", legacy.stderr);
    assert!(legacy.stderr.contains("read100:"), "{}", legacy.stderr);
    assert!(legacy.files.is_empty());

    // Reads without usable reference bases: `legacy` skips them, counts them
    // all and names the first ten.
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures");
    let fixture = fs::read_to_string(fixtures.join("no_md_all_skipped.sam")).expect("a fixture");
    let mut text = String::new();
    for line in fixture.lines().filter(|line| line.starts_with('@')) {
        text.push_str(line);
        text.push('\n');
    }
    let mut names = Vec::new();
    for copy in 0..700 {
        for read in fixture.lines().filter(|line| !line.starts_with('@')) {
            let name = format!("{}_{copy}", read.split('\t').next().expect("a name"));
            text.push_str(&many_reads::with_field(read, 0, &name));
            text.push('\n');
            names.push(name);
        }
    }
    fs::write(directory.join("skipped.sam"), text).expect("file written");
    let reference = fixtures.join("masked.fa");
    let reference = reference.to_str().expect("a path in UTF-8");
    let skipped = same_for_all(
        &directory,
        "legacy",
        &["-i", "skipped.sam", "-r", reference],
        None,
    );
    assert_eq!(skipped.code, Some(0), "{}", skipped.stderr);
    let listed: Vec<&str> = skipped
        .stderr
        .lines()
        .filter_map(|line| line.strip_prefix("  skipped, no usable reference bases: "))
        .collect();
    assert_eq!(listed, names[..10]);
    assert!(
        skipped
            .stderr
            .contains(&format!("... and {} more skipped", names.len() - 10)),
        "{}",
        skipped.stderr
    );

    // A line that is no record, far into the file and without a line feed at
    // the end of the file: the error names the record, and the warning about
    // the end of the file comes for any number of threads.
    let mut lines = many();
    lines[12_345] = many_reads::with_field(&lines[12_345], 3, "here");
    let text = many_reads::sam(&lines);
    fs::write(directory.join("broken.sam"), text.trim_end()).expect("file written");
    for command in ["profile", "legacy"] {
        let broken = same_for_all(&directory, command, &["-i", "broken.sam"], None);
        assert_eq!(broken.code, Some(2), "{}", broken.stderr);
        assert!(broken.stderr.contains("record 12346"), "{}", broken.stderr);
        assert!(
            broken.stderr.contains("does not end with a line feed"),
            "{}",
            broken.stderr
        );
        assert!(broken.files.is_empty());
    }

    // With fewer reads than come before that line, it is not read and the
    // run succeeds. The end of a file is looked up all the same; of standard
    // input it is not known, and nothing is said about it.
    // The plots are named the same, as the summary and the report name the
    // input.
    let fewer = ["--max-reads", "1000", "--title", "reads"];
    let from_file = [&["-i", "broken.sam"], &fewer[..]].concat();
    let stopped = same_for_all(&directory, "profile", &from_file, None);
    assert_eq!(stopped.code, Some(0), "{}", stopped.stderr);
    assert!(
        stopped.stderr.contains("stopped at 1000 reads")
            && stopped.stderr.contains("does not end with a line feed"),
        "{}",
        stopped.stderr
    );
    let from_stdin = [&["-i", "-"], &fewer[..]].concat();
    let piped = same_for_all(
        &directory,
        "profile",
        &from_stdin,
        Some(&directory.join("broken.sam")),
    );
    assert_eq!(piped.code, Some(0), "{}", piped.stderr);
    assert!(
        piped.stderr.contains("stopped at 1000 reads") && !piped.stderr.contains("line feed"),
        "{}",
        piped.stderr
    );
    for (name, content) in &stopped.files {
        if name != "damageprofiler-rs.json" && name != "report.html" {
            assert!(piped.files[name] == *content, "{name}");
        }
    }

    // A BAM file without its closing block, on standard input. Threads that
    // unpack read ahead and come to the end of the stream; one thread that
    // stops after two reads of four does not. Neither says anything about
    // the end.
    let whole = fs::read(fixtures.join("bam/softclip.bam")).expect("a fixture");
    fs::write(directory.join("cut.bam"), &whole[..whole.len() - 28]).expect("file written");
    let cut = same_for_all(
        &directory,
        "profile",
        &["-i", "-", "--max-reads", "2"],
        Some(&directory.join("cut.bam")),
    );
    assert_eq!(cut.code, Some(0), "{}", cut.stderr);
    assert!(
        cut.stderr.contains("stopped at 2 reads") && !cut.stderr.contains("cut off"),
        "{}",
        cut.stderr
    );
    // Read to its end, the stream is known to lack its closing block.
    let read_out = same_for_all(
        &directory,
        "profile",
        &["-i", "-"],
        Some(&directory.join("cut.bam")),
    );
    assert_eq!(read_out.code, Some(0), "{}", read_out.stderr);
    assert!(read_out.stderr.contains("cut off"), "{}", read_out.stderr);
}

#[test]
fn the_number_of_threads_has_limits() {
    let directory = scratch("limits");
    fs::write(
        directory.join("few.sam"),
        many_reads::sam(&many_reads::records(5)),
    )
    .expect("file");
    for threads in ["0", "257", "-1", "many", ""] {
        for command in ["profile", "legacy"] {
            let outcome = run(&directory, command, &["-i", "few.sam"], threads, None);
            assert_eq!(
                outcome.code,
                Some(1),
                "{command} --threads {threads:?}: {}",
                outcome.stderr
            );
            assert!(outcome.files.is_empty());
        }
    }
    // The short form of `profile`, and the largest number.
    let out = directory.join("short");
    Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .args(["profile", "-i"])
        .arg(directory.join("few.sam"))
        .arg("-o")
        .arg(&out)
        .args(["-@", "256"])
        .assert()
        .success();
    assert_eq!(tree(&out).len(), 13);
}
