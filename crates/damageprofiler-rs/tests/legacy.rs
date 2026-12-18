//! The `legacy` command against the recorded runs of DamageProfiler 1.1.
//!
//! Every case under `tests/golden/damageprofiler` is run with its own arguments, in
//! a directory that holds its inputs under the names the Java tool saw. Where the
//! Java tool wrote tables, the output tree has to be the same, file for file and
//! byte for byte. Where it failed, the test says what this tool does instead.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Output;

use assert_cmd::Command;

fn repository() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

/// The quoted strings of the `key = [...]` line of a `case.toml`.
fn list(text: &str, key: &str) -> Vec<String> {
    let start = format!("{key} = [");
    text.lines()
        .find(|line| line.starts_with(&start))
        .map(|line| {
            line.split('"')
                .skip(1)
                .step_by(2)
                .map(str::to_owned)
                .collect()
        })
        .unwrap_or_default()
}

/// What a case ran and what came of it.
struct Run {
    /// Standard error, exit code.
    output: Output,
    /// Files below the output directory, by relative path.
    files: BTreeMap<String, Vec<u8>>,
}

/// All files below a directory, by path relative to it.
fn tree(directory: &Path) -> BTreeMap<String, Vec<u8>> {
    fn visit(root: &Path, directory: &Path, files: &mut BTreeMap<String, Vec<u8>>) {
        let Ok(entries) = fs::read_dir(directory) else {
            return;
        };
        for entry in entries {
            let path = entry.expect("directory entry").path();
            if path.is_dir() {
                visit(root, &path, files);
            } else {
                let name = path.strip_prefix(root).expect("below the root");
                let name = name.to_string_lossy().replace('\\', "/");
                files.insert(name, fs::read(&path).expect("readable file"));
            }
        }
    }
    let mut files = BTreeMap::new();
    visit(directory, directory, &mut files);
    files
}

/// Runs a golden case with this tool.
fn run(case: &str) -> Run {
    let root = repository();
    let directory = root.join("tests/golden/damageprofiler").join(case);
    let text = fs::read_to_string(directory.join("case.toml")).expect("case.toml");

    let work = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("legacy")
        .join(case);
    if work.exists() {
        fs::remove_dir_all(&work).expect("old working directory removed");
    }
    fs::create_dir_all(&work).expect("working directory");
    for input in list(&text, "inputs") {
        let source = directory.join(&input);
        fs::copy(&source, work.join(source.file_name().expect("file name"))).expect("input copied");
    }
    // [[renamed_inputs]]: file = "...", then name = "...".
    let value = |line: &str| line.split('"').nth(1).expect("a quoted value").to_owned();
    let mut file = None;
    for line in text.lines() {
        if line.starts_with("file = ") {
            file = Some(value(line));
        } else if line.starts_with("name = ") {
            let target = work.join(value(line));
            fs::create_dir_all(target.parent().expect("a parent")).expect("input directory");
            fs::copy(
                directory.join(file.take().expect("file before name")),
                target,
            )
            .expect("input copied");
        }
    }

    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary is built by cargo")
        .arg("legacy")
        .args(list(&text, "args"))
        .current_dir(&work)
        .output()
        .expect("the binary runs");
    Run {
        output,
        files: tree(&work.join("out")),
    }
}

/// What the Java tool wrote for a case, without its console output.
fn java(case: &str) -> BTreeMap<String, Vec<u8>> {
    let mut files = tree(
        &repository()
            .join("tests/golden/damageprofiler")
            .join(case)
            .join("expected"),
    );
    files.retain(|name, _| !name.starts_with('_'));
    files
}

fn stderr(run: &Run) -> String {
    String::from_utf8_lossy(&run.output.stderr).into_owned()
}

/// Cases in which the Java tool wrote its tables and this tool writes the same.
const SAME: [&str; 25] = [
    "basic",
    "chrT-md",
    "chrT-md-and-reference",
    "chrT-no-md-with-reference",
    "flags",
    "gi-name-md-and-reference",
    "indels",
    "input-path-and-odd-name",
    "md-malformed-with-reference",
    "md-shapes",
    "no-md-masked-reference",
    "only-merged",
    "softclip",
    "species-file",
    "species-file-and-list",
    "species-file-empty-line",
    "species-file-spaces",
    "species-list",
    "species-name-is-prefix",
    "species-single",
    "sslib",
    "threshold-10",
    "threshold-100",
    "two-refs-default",
    // Differences listed in DIFFERENT.
    "md-run-over-deletion-clipped",
];

/// Files that are known to differ in those cases.
const DIFFERENT: [(&str, &str); 2] = [
    // D-17: the Java tool counts the length of one read twice.
    ("md-run-over-deletion-clipped", "lgdistribution.txt"),
    ("md-run-over-deletion-clipped", "dmgprof.json"),
];

#[test]
fn output_trees_equal_the_java_tools() {
    for case in SAME {
        let run = run(case);
        assert!(run.output.status.success(), "{case}: {}", stderr(&run));
        let java = java(case);
        assert_eq!(
            run.files.keys().collect::<Vec<_>>(),
            java.keys().collect::<Vec<_>>(),
            "{case}: file names"
        );
        for (name, expected) in &java {
            let equal = &run.files[name] == expected;
            if DIFFERENT.contains(&(case, name.as_str())) {
                assert!(!equal, "{case}/{name} no longer differs");
            } else {
                assert!(equal, "{case}/{name} differs from the Java tool's file");
            }
        }
    }
}

/// D-11. With every read skipped, the Java tool stops with exit code 1 after eight
/// files. This tool writes those eight identically, adds the other two and succeeds.
#[test]
fn every_read_skipped() {
    let case = "all-reads-skipped";
    let run = run(case);
    assert!(run.output.status.success(), "{}", stderr(&run));
    let java = java(case);
    assert_eq!(java.len(), 8);
    for (name, expected) in &java {
        assert_eq!(&run.files[name], expected, "{name}");
    }
    assert_eq!(run.files.len(), 10);
    assert!(stderr(&run).contains("skipped, no usable reference bases: iupac_read_a"));
    assert!(stderr(&run).contains("no reads to count"));
}

/// D-11. No read passes `-only_merged`: the Java tool fails, this tool writes files
/// that hold zeros.
#[test]
fn no_reads_at_all() {
    let run = run("only-merged-zero-reads");
    assert!(run.output.status.success(), "{}", stderr(&run));
    assert!(java("only-merged-zero-reads").is_empty());
    assert_eq!(run.files.len(), 10);
    assert!(stderr(&run).contains("no reads to count"));
}

/// D-11. A name of the species list that no read is aligned to: the Java tool writes
/// nothing for it, this tool writes files that hold zeros. The other names are the same.
#[test]
fn a_species_without_reads() {
    let case = "species-without-reads";
    let run = run(case);
    assert!(run.output.status.success(), "{}", stderr(&run));
    let java = java(case);
    assert_eq!(java.len(), 20);
    for (name, expected) in &java {
        assert_eq!(&run.files[name], expected, "{name}");
    }
    let extra: Vec<&String> = run
        .files
        .keys()
        .filter(|name| !java.contains_key(*name))
        .collect();
    assert_eq!(extra.len(), 10);
    assert!(
        extra.iter().all(|name| name.starts_with("absent/")),
        "{extra:?}"
    );
    let lengths = String::from_utf8_lossy(&run.files["absent/lgdistribution.txt"]).into_owned();
    assert!(
        lengths
            .lines()
            .all(|line| !line.starts_with(|c: char| c.is_ascii_digit())),
        "{lengths}"
    );
    assert!(stderr(&run).contains("DamageProfiler 1.1 writes nothing for this name"));
}

/// D-15 and D-16. Reference names that contain `ref` and a FASTA without an index
/// make the Java tool fail. Here they are ordinary input.
#[test]
fn inputs_the_java_tool_fails_on() {
    for (case, same_as, whole_files) in [
        // The reads have MD tags, so the reference changes nothing.
        ("reference-without-fai", "basic", true),
        ("reference-name-contains-ref", "basic", true),
        // The same reads without MD tags, in a file of another name.
        (
            "gi-name-no-md-with-reference",
            "gi-name-md-and-reference",
            false,
        ),
    ] {
        let run = run(case);
        assert!(run.output.status.success(), "{case}: {}", stderr(&run));
        assert!(java(case).is_empty(), "{case}: the Java tool wrote files");
        let other = java(same_as);
        assert_eq!(
            run.files.keys().collect::<Vec<_>>(),
            other.keys().collect::<Vec<_>>(),
            "{case}"
        );
        for (name, theirs) in &other {
            let ours = &run.files[name];
            if whole_files {
                assert_eq!(ours, theirs, "{case}/{name}");
            } else if name.ends_with(".txt") && name != "editDistance.txt" {
                // Without the three header lines, which name the input file.
                let body = |bytes: &[u8]| -> Vec<String> {
                    String::from_utf8_lossy(bytes)
                        .lines()
                        .skip(3)
                        .map(str::to_owned)
                        .collect()
                };
                assert_eq!(body(ours), body(theirs), "{case}/{name}");
            }
        }
    }
}

/// D-17. A read without a usable `MD` tag and no reference: both tools stop and name
/// no output, the Java tool with exit code 1, this tool with 2.
#[test]
fn a_read_without_reference_bases_stops_the_run() {
    for (case, read) in [
        // The first read of the file.
        ("chrT-no-md-no-reference", None),
        // The read at which the Java tool stops, too.
        ("md-malformed-no-reference", Some("md_too_short")),
    ] {
        let run = run(case);
        assert_eq!(
            run.output.status.code(),
            Some(2),
            "{case}: {}",
            stderr(&run)
        );
        assert!(run.files.is_empty(), "{case}: files were written");
        assert!(stderr(&run).contains("error: "), "{case}");
        if let Some(read) = read {
            assert!(
                stderr(&run).contains(&format!("read {read}: ")),
                "{case}: {}",
                stderr(&run)
            );
        }
    }
}

#[test]
fn errors_on_the_command_line_and_missing_input() {
    // The Java tool prints its help and exits with 0 when -o is missing, and exits
    // with 0 when the input does not exist (D-11).
    for (case, code) in [
        ("exit-no-output-arg", 1),
        ("exit-unknown-option", 1),
        ("exit-missing-input", 2),
        // D-04: the Java tool fails with these after it has started.
        ("length-50", 1),
        ("length-200", 1),
        ("threshold-above-length", 1),
    ] {
        let run = run(case);
        assert_eq!(
            run.output.status.code(),
            Some(code),
            "{case}: {}",
            stderr(&run)
        );
        assert!(stderr(&run).contains("error: "), "{case}: {}", stderr(&run));
        assert!(run.files.is_empty(), "{case}: files were written");
    }
}

#[test]
fn version_and_help() {
    let run = run("version");
    assert!(run.output.status.success());
    let out = String::from_utf8_lossy(&run.output.stdout).into_owned();
    assert!(out.starts_with("damageprofiler-rs "), "{out}");
    assert!(out.contains("DamageProfiler v1.1"), "{out}");

    let help = Command::cargo_bin("damageprofiler-rs")
        .expect("binary")
        .args(["legacy", "-h"])
        .output()
        .expect("the binary runs");
    assert!(help.status.success());
    let help = String::from_utf8_lossy(&help.stdout).into_owned();
    for option in [
        "-i",
        "-o",
        "-r",
        "-t",
        "-s",
        "-sf",
        "-l",
        "-title",
        "-yaxis_dp_max",
        "-color_c_t",
        "-color_g_a",
        "-color_insertions",
        "-color_deletions",
        "-color_other",
        "-only_merged",
        "-sslib",
        "-h",
        "-v",
    ] {
        assert!(
            help.contains(&format!("{option} ")) || help.contains(&format!("{option},")),
            "{option}"
        );
    }
}

/// Every golden case of the Java tool is looked at by one of the tests above.
#[test]
fn no_case_is_left_out() {
    let covered: Vec<&str> = SAME
        .into_iter()
        .chain([
            "all-reads-skipped",
            "only-merged-zero-reads",
            "species-without-reads",
            "reference-without-fai",
            "reference-name-contains-ref",
            "gi-name-no-md-with-reference",
            "chrT-no-md-no-reference",
            "md-malformed-no-reference",
            "exit-no-output-arg",
            "exit-unknown-option",
            "exit-missing-input",
            "length-50",
            "length-200",
            "threshold-above-length",
            "version",
        ])
        .collect();
    let mut cases: Vec<String> = fs::read_dir(repository().join("tests/golden/damageprofiler"))
        .expect("golden cases")
        .map(|entry| {
            entry
                .expect("entry")
                .file_name()
                .to_string_lossy()
                .into_owned()
        })
        .collect();
    cases.sort();
    let missing: Vec<&String> = cases
        .iter()
        .filter(|case| !covered.contains(&case.as_str()))
        .collect();
    assert!(missing.is_empty(), "cases without a test: {missing:?}");
}

/// Under the name of the Java tool, the program is the `legacy` command.
#[test]
fn invoked_as_damageprofiler() {
    let work = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("legacy")
        .join("_as-damageprofiler");
    if work.exists() {
        fs::remove_dir_all(&work).expect("old working directory removed");
    }
    fs::create_dir_all(&work).expect("working directory");
    let program = work.join(format!("damageprofiler{}", std::env::consts::EXE_SUFFIX));
    fs::copy(assert_cmd::cargo::cargo_bin("damageprofiler-rs"), &program).expect("binary copied");
    fs::copy(
        repository().join("tests/fixtures/basic.sam"),
        work.join("basic.sam"),
    )
    .expect("input");

    let output = std::process::Command::new(&program)
        .args(["-i", "basic.sam", "-o", "out"])
        .current_dir(&work)
        .output()
        .expect("the copy runs");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(tree(&work.join("out")), java("basic"));
}
