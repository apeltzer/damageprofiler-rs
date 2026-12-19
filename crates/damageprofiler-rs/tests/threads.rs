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

#[test]
fn files_and_messages_are_the_same() {
    let directory = scratch("same");
    fs::write(directory.join("many.sam"), many_reads::sam(&many())).expect("file written");

    let legacy = same_for_all(&directory, "legacy", &["-i", "many.sam"], None);
    assert_eq!(legacy.code, Some(0), "{}", legacy.stderr);
    assert_eq!(legacy.files.len(), 10);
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
    assert_eq!(species.files.len(), 20);

    let profile = same_for_all(&directory, "profile", &["-i", "many.sam"], None);
    assert_eq!(profile.code, Some(0), "{}", profile.stderr);
    assert_eq!(profile.files.len(), 7);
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
    assert_eq!(groups.files.len(), 7);
    assert!(
        groups.stderr.contains("2 groups by reference"),
        "{}",
        groups.stderr
    );
    // More rows in the tables, and the same counts of all reads.
    assert!(groups.files["counts.tsv"].len() > 2 * profile.files["counts.tsv"].len());
    assert!(groups.files["counts.tsv"].starts_with(&profile.files["counts.tsv"]));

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
        "composition.tsv",
    ] {
        assert!(piped.files[name] == profile.files[name], "{name}");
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
    assert_eq!(tree(&out).len(), 7);
}
