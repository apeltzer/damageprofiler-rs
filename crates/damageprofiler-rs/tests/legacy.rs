//! The `legacy` command against the recorded runs of DamageProfiler 1.1.
//!
//! Every case under `tests/golden/damageprofiler` is run with its own arguments, in
//! a directory that holds its inputs under the names the Java tool saw. Where the
//! Java tool wrote tables, the output tree has to be the same, file for file and
//! byte for byte. Where it failed, the test says what this tool does instead.
//!
//! The recordings hold no plots, which this tool draws in its own way: they are
//! kept apart from the tables here, and `tests/legacy_plots.rs` tests them.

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

/// The plot files, which the recordings do not hold, besides the summary of
/// several species, `<input>_summary.pdf`.
const PLOTS: [&str; 8] = [
    "DamagePlot.pdf",
    "DamagePlot_five_prime.svg",
    "DamagePlot_three_prime.svg",
    "Length_plot.pdf",
    "Length_plot_combined_data.svg",
    "Length_plot_forward_reverse_separated.svg",
    "edit_distance.pdf",
    "edit_distance.svg",
];

/// What a case ran and what came of it.
struct Run {
    /// Standard error, exit code.
    output: Output,
    /// Files below the output directory other than plots, by relative path.
    files: BTreeMap<String, Vec<u8>>,
    /// The plots, by relative path.
    plots: BTreeMap<String, Vec<u8>>,
}

/// Whether a path names a plot file.
fn is_plot(name: &str) -> bool {
    PLOTS.contains(&name.rsplit('/').next().unwrap_or(name))
        || (!name.contains('/') && name.ends_with("_summary.pdf"))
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
    run_with(case, case, &[])
}

/// Runs a golden case with more arguments, in a working directory of its own.
fn run_with(case: &str, work: &str, more: &[&str]) -> Run {
    let root = repository();
    let directory = root.join("tests/golden/damageprofiler").join(case);
    let text = fs::read_to_string(directory.join("case.toml")).expect("case.toml");

    let work = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("legacy")
        .join(work);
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
        .args(more)
        .current_dir(&work)
        .output()
        .expect("the binary runs");
    let (plots, files) = tree(&work.join("out"))
        .into_iter()
        .partition(|(name, _)| is_plot(name));
    Run {
        output,
        files,
        plots,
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
const SAME: [&str; 30] = [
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
    "reference-length-differs-md",
    "reference-length-differs-no-md",
    "short-reads",
    "single-read-forward",
    "single-read-reverse",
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
        // The plots under the names and in the folders of the Java tool's
        // run, with its summary of several species, `<input>_summary.pdf`.
        let provenance: serde_json::Value = serde_json::from_slice(
            &fs::read(
                repository()
                    .join("tests/golden/damageprofiler")
                    .join(case)
                    .join("provenance.json"),
            )
            .expect("a provenance file"),
        )
        .expect("JSON");
        let mut expected: Vec<&str> = provenance["files_written"]
            .as_array()
            .expect("the files written")
            .iter()
            .map(|name| name.as_str().expect("a name"))
            .filter(|name| name.ends_with(".svg") || name.ends_with(".pdf"))
            .collect();
        expected.sort_unstable();
        assert!(!expected.is_empty(), "{case}: no plots recorded");
        let found: Vec<&str> = run.plots.keys().map(String::as_str).collect();
        assert_eq!(found, expected, "{case}: plots");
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

/// D-11. Nothing to count: no read passes `-only_merged`, the file has only a
/// header, or all its reads are unmapped. The Java tool fails with a
/// `NullPointerException` and writes nothing. This tool writes all ten files,
/// and they can be read: the tables have their headers, and the JSON file has
/// every key that MultiQC asks for.
#[test]
fn no_reads_at_all() {
    for case in ["only-merged-zero-reads", "header-only", "only-unmapped"] {
        let run = run(case);
        assert!(run.output.status.success(), "{case}: {}", stderr(&run));
        assert!(java(case).is_empty(), "{case}");
        assert_eq!(run.files.len(), 10, "{case}");
        assert!(stderr(&run).contains("no reads to count"), "{case}");
        let text = |name: &str| String::from_utf8(run.files[name].clone()).expect("UTF-8");

        let json: serde_json::Value = serde_json::from_str(&text("dmgprof.json")).expect("JSON");
        assert_eq!(json["metadata"]["version"], "1.1", "{case}");
        assert!(json["metadata"]["sample_name"].is_string(), "{case}");
        for key in ["lendist_fw", "lendist_rv"] {
            assert_eq!(
                json[key].as_object().map(serde_json::Map::len),
                Some(0),
                "{case} {key}"
            );
        }
        for key in ["dmg_5p", "dmg_3p"] {
            let values = json[key]
                .as_array()
                .unwrap_or_else(|| panic!("{case}: no {key}"));
            assert_eq!(values.len(), 25, "{case} {key}");
            assert!(
                values.iter().all(|value| value.as_f64() == Some(0.0)),
                "{case} {key}"
            );
        }
        for key in ["std", "median", "mean_readlength"] {
            assert_eq!(
                json["summary_stats"][key].as_f64(),
                Some(0.0),
                "{case} {key}"
            );
        }

        // Tables: the three header lines, the column names, and rows of zeros or none.
        let rows = |name: &str| -> Vec<String> {
            text(name)
                .lines()
                .filter(|line| !line.starts_with('#'))
                .skip(1)
                .map(str::to_owned)
                .collect()
        };
        assert!(rows("lgdistribution.txt").is_empty(), "{case}");
        assert!(rows("misincorporation.txt").is_empty(), "{case}");
        assert!(rows("editDistance.txt").is_empty(), "{case}");
        for name in ["5pCtoT_freq.txt", "3pGtoA_freq.txt"] {
            let rows = rows(name);
            assert_eq!(rows.len(), 25, "{case} {name}");
            assert!(
                rows.iter().all(|row| row.ends_with("\t0.0")),
                "{case} {name}"
            );
        }
        for name in [
            "5p_freq_misincorporations.txt",
            "3p_freq_misincorporations.txt",
        ] {
            let rows = rows(name);
            assert_eq!(rows.len(), 25, "{case} {name}");
            assert!(
                rows.iter()
                    .all(|row| row.split('\t').skip(1).all(|value| value == "0.000000")),
                "{case} {name}"
            );
        }
        let composition = rows("DNA_composition_sample.txt");
        assert_eq!(composition.len(), 400, "{case}");
        assert!(
            composition
                .iter()
                .all(|row| row.ends_with("\t0\t0\t0\t0\t0")),
            "{case}"
        );
        // Where the Java tool divides by the number of bases it writes NaN, as it
        // does in the one case of this kind that it survives (all-reads-skipped).
        assert_eq!(
            text("DNA_comp_genome.txt").matches("NaN").count(),
            8,
            "{case}"
        );
        for name in run
            .files
            .keys()
            .filter(|name| *name != "DNA_comp_genome.txt")
        {
            assert!(!text(name).contains("NaN"), "{case} {name}");
        }
    }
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

/// D-20. The header gives the reference sequence another length than the FASTA
/// has. The Java tool says nothing, and its files are in the list of equal
/// output above; this tool writes the same files and warns.
#[test]
fn a_reference_of_another_length_is_reported() {
    for case in [
        "reference-length-differs-md",
        "reference-length-differs-no-md",
    ] {
        let theirs = fs::read_to_string(
            repository()
                .join("tests/golden/damageprofiler")
                .join(case)
                .join("expected/_stderr.txt"),
        )
        .expect("the Java tool's standard error");
        assert_eq!(theirs, "", "{case}: the Java tool said something");
        let run = run_with(case, &format!("_warning-{case}"), &[]);
        assert!(run.output.status.success(), "{case}");
        assert!(
            stderr(&run).contains(
                "warning: the reference does not fit the input: sequence chrT has 500 bases"
            ),
            "{case}: {}",
            stderr(&run)
        );
    }
}

/// OP-02. With `--compat fixed` three defects of the Java tool's writers are
/// corrected and nothing else changes: seven files are the Java tool's, and the
/// other three differ from them in the stated way only.
#[test]
fn compat_fixed() {
    for case in [
        "basic",
        "indels",
        "softclip",
        "two-refs-default",
        "threshold-100",
    ] {
        let run = run_with(case, &format!("_fixed-{case}"), &["--compat", "fixed"]);
        assert!(run.output.status.success(), "{case}: {}", stderr(&run));
        assert!(stderr(&run).contains("--compat fixed"), "{case}");
        let java = java(case);
        assert_eq!(run.files.len(), 10, "{case}");
        let text = |files: &BTreeMap<String, Vec<u8>>, name: &str| -> String {
            String::from_utf8(files[name].clone()).expect("UTF-8")
        };
        for (name, theirs) in &java {
            let changed = ["misincorporation.txt", "editDistance.txt", "dmgprof.json"];
            if !changed.contains(&name.as_str()) {
                assert_eq!(&run.files[name], theirs, "{case}/{name}");
            }
        }

        // D-02: every row has 30 fields, and taking the tab after G>T out of the
        // rows of the last three blocks gives the Java tool's file.
        let ours = text(&run.files, "misincorporation.txt");
        let mut as_java = String::new();
        for (index, line) in ours.lines().enumerate() {
            let fields: Vec<&str> = line.split('\t').collect();
            if line.starts_with('#') {
                as_java.push_str(line);
            } else {
                assert_eq!(fields.len(), 30, "{case}: {line}");
                // Three comment lines, the header and the 100 rows of the first block.
                if index < 104 {
                    as_java.push_str(line);
                } else {
                    as_java.push_str(&fields[..21].join("\t"));
                    as_java.push_str(&fields[21..].join("\t"));
                }
            }
            as_java.push('\n');
        }
        assert_eq!(as_java, text(&java, "misincorporation.txt"), "{case}");

        // D-01: the same distances as in the Java tool's file, in ascending
        // order, with as many reads in total as there are in the length table.
        let rows = |content: &str| -> Vec<(f64, u64)> {
            content
                .lines()
                .skip(2)
                .map(|line| {
                    let (distance, count) = line.split_once('\t').expect("two fields");
                    (
                        distance.parse().expect("a distance"),
                        count.parse().expect("a count"),
                    )
                })
                .collect()
        };
        let ours = rows(&text(&run.files, "editDistance.txt"));
        let mut theirs = rows(&text(&java, "editDistance.txt"));
        theirs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let distances = |rows: &[(f64, u64)]| rows.iter().map(|row| row.0).collect::<Vec<f64>>();
        assert_eq!(distances(&ours), distances(&theirs), "{case}");
        assert!(theirs.iter().all(|row| row.1 == 0), "{case}");
        let mut lengths: Vec<f64> = Vec::new();
        for line in text(&java, "lgdistribution.txt").lines().skip(5) {
            let fields: Vec<&str> = line.split('\t').collect();
            let count: usize = fields[2].parse().expect("a count");
            lengths.extend(std::iter::repeat_n(
                fields[1].parse::<f64>().expect("a length"),
                count,
            ));
        }
        assert_eq!(
            ours.iter().map(|row| row.1).sum::<u64>(),
            lengths.len() as u64,
            "{case}"
        );

        // D-03 and D-19: the JSON file holds the same values, except that mean,
        // median and standard deviation are those of the lengths.
        let ours_text = text(&run.files, "dmgprof.json");
        let mut ours: serde_json::Value = serde_json::from_str(&ours_text).expect("JSON");
        let mut theirs: serde_json::Value =
            serde_json::from_str(&text(&java, "dmgprof.json")).expect("JSON");
        let ours_summary = ours["summary_stats"].take();
        let theirs_summary = theirs["summary_stats"].take();
        assert_eq!(ours, theirs, "{case}");
        lengths.sort_by(f64::total_cmp);
        let n = lengths.len();
        let mean = lengths.iter().sum::<f64>() / n as f64;
        let variance =
            lengths.iter().map(|l| (l - mean) * (l - mean)).sum::<f64>() / (n as f64 - 1.0);
        let median = f64::midpoint(lengths[(n - 1) / 2], lengths[n / 2]);
        for (key, expected) in [
            ("mean_readlength", mean),
            ("median", median),
            ("std", variance.sqrt()),
        ] {
            let value = ours_summary[key].as_f64().expect("a number");
            assert!(
                (value - expected).abs() < 1e-9,
                "{case} {key}: {value} is not {expected}"
            );
        }
        // The Java tool's mean is another number, unless all reads have one length.
        if lengths[0] != lengths[n - 1] {
            assert_ne!(
                ours_summary["mean_readlength"], theirs_summary["mean_readlength"],
                "{case}"
            );
        }
        // The lengths are in ascending order.
        let keys: Vec<u32> = ours_text
            .split("\"lendist_fw\": {")
            .nth(1)
            .and_then(|rest| rest.split('}').next())
            .expect("the forward lengths")
            .lines()
            .filter_map(|line| {
                line.trim()
                    .strip_prefix('"')?
                    .split('"')
                    .next()?
                    .parse()
                    .ok()
            })
            .collect();
        assert!(!keys.is_empty() && keys.is_sorted(), "{case}: {keys:?}");
    }

    // For reads without clipped bases the distances are those of the NM tags.
    let run = run_with("basic", "_fixed-nm", &["--compat=fixed"]);
    let table = String::from_utf8(run.files["editDistance.txt"].clone()).expect("UTF-8");
    assert!(
        table.ends_with("Occurrences\n0.0\t24\n1.0\t19\n2.0\t11\n3.0\t6\n"),
        "{table}"
    );

    let unknown = run_with("basic", "_fixed-unknown", &["--compat", "better"]);
    assert_eq!(unknown.output.status.code(), Some(1));
    assert!(unknown.files.is_empty());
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
            "header-only",
            "only-unmapped",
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
    // A link and not a copy: Linux does not start a file that is open for
    // writing, and a program that another test starts meanwhile can hold a copy
    // open a moment longer than it takes to write.
    fs::hard_link(assert_cmd::cargo::cargo_bin("damageprofiler-rs"), &program)
        .expect("binary linked");
    fs::copy(
        repository().join("tests/fixtures/basic.sam"),
        work.join("basic.sam"),
    )
    .expect("input");

    let output = std::process::Command::new(&program)
        .args(["-i", "basic.sam", "-o", "out"])
        .current_dir(&work)
        .output()
        .expect("the program runs");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let mut files = tree(&work.join("out"));
    files.retain(|name, _| !is_plot(name));
    assert_eq!(files, java("basic"));
}
