//! Golden files: run a pinned original tool on a small input and record what it wrote.
//!
//! A case is a directory `tests/golden/<tool>/<case>/` holding `case.toml` and its
//! input files. Running the case puts the tool's output into `expected/` and a
//! `provenance.json` next to it. Expected output is only ever produced this way:
//! by the original tool, from a container pinned by digest in
//! `reference-tools/manifest.toml`.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use anyhow::{Context, Result, bail, ensure};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

/// `reference-tools/manifest.toml`.
#[derive(Deserialize)]
pub(crate) struct Manifest {
    pub(crate) tools: BTreeMap<String, Tool>,
}

/// One pinned original tool.
#[derive(Deserialize, Serialize, Clone)]
pub(crate) struct Tool {
    /// Version of the tool as its authors name it.
    pub(crate) version: String,
    /// Container repository, without tag or digest.
    pub(crate) image: String,
    /// Human-readable tag the digest was resolved from.
    pub(crate) tag: String,
    /// Manifest digest; this is what is actually run.
    pub(crate) digest: String,
    /// Platform of the image.
    pub(crate) platform: String,
    /// Program and fixed leading arguments inside the container.
    pub(crate) command: Vec<String>,
    /// Interpreter or runtime the tool runs on, recorded because output can depend on it.
    pub(crate) runtime: Option<String>,
    /// File-name suffixes that are never stored: logs, plots and other files
    /// that contain timestamps or are outside the equivalence rules.
    #[serde(default)]
    pub(crate) ignore: Vec<String>,
    /// Variables of the environment the tool needs, such as a `HOME` that can
    /// be written to.
    #[serde(default)]
    pub(crate) environment: BTreeMap<String, String>,
}

/// `case.toml`.
#[derive(Deserialize)]
struct Case {
    /// Key into the manifest.
    tool: String,
    /// What behaviour the case demonstrates.
    description: String,
    /// Arguments after the tool's command.
    args: Vec<String>,
    /// Input files, relative to the case directory; copied into the working directory by name.
    #[serde(default)]
    inputs: Vec<String>,
    /// Input files copied under another name, which may contain directories.
    #[serde(default)]
    renamed_inputs: Vec<RenamedInput>,
    /// Input file fed to standard input.
    stdin: Option<String>,
    /// Directory, relative to the working directory, whose files are the result.
    output_dir: Option<String>,
    /// Store standard output under this name.
    stdout_file: Option<String>,
    /// Store standard output and standard error as `_stdout.txt` and `_stderr.txt`.
    #[serde(default)]
    keep_streams: bool,
    /// How far a number may be from the stored one with `--check`, relative
    /// to the stored number and at least to 1. For numbers whose last digits
    /// depend on the processor; without it the bytes have to be the same.
    tolerance: Option<f64>,
    /// The tool writes the lines after the first in an order that changes from
    /// run to run. They are sorted before they are stored or compared.
    #[serde(default)]
    unordered: bool,
    /// Columns of a comma-separated table, by their names in its first line,
    /// that `--check` does not compare, because they depend on the processor
    /// by more than a tolerance could allow for.
    #[serde(default)]
    unsteady_columns: Vec<String>,
}

/// An input file and the path it gets in the working directory.
#[derive(Deserialize)]
struct RenamedInput {
    /// The file, relative to the case directory.
    file: String,
    /// Its path in the working directory.
    name: String,
}

/// What is written to `provenance.json`.
#[derive(Serialize)]
struct Provenance<'a> {
    description: &'a str,
    tool: &'a str,
    tool_version: &'a str,
    image: String,
    platform: &'a str,
    runtime: Option<&'a str>,
    command: Vec<String>,
    inputs_sha256: BTreeMap<String, String>,
    exit_code: Option<i32>,
    files_written: Vec<String>,
    files_stored: Vec<String>,
    generated_utc: String,
}

/// Files a case produced, by path relative to `expected/`.
pub(crate) type Outputs = BTreeMap<String, Vec<u8>>;

/// Runs every case whose path contains `filter`. With `check`, compares against
/// the stored files instead of replacing them.
pub fn run(check: bool, filter: Option<&str>) -> Result<()> {
    let root = repo_root()?;
    let manifest = manifest(&root)?;

    let mut cases = Vec::new();
    find_cases(&root.join("tests/golden"), &mut cases)?;
    cases.sort();

    let mut ran = 0;
    let mut drifted = Vec::new();
    for dir in cases {
        let name = dir
            .strip_prefix(root.join("tests/golden"))?
            .to_string_lossy()
            .into_owned();
        if filter.is_some_and(|f| !name.contains(f)) {
            continue;
        }
        ran += 1;
        let case: Case = toml::from_str(&fs::read_to_string(dir.join("case.toml"))?)
            .with_context(|| format!("parsing {name}/case.toml"))?;
        let tool = manifest
            .tools
            .get(&case.tool)
            .with_context(|| format!("{name}: tool `{}` is not in the manifest", case.tool))?;

        let mut result = run_case(&root, &dir, &name, &case, tool)
            .with_context(|| format!("running case {name}"))?;
        if case.unordered {
            sort_lines(&mut result.outputs);
        }

        if check {
            let mut stored = read_tree(&dir.join("expected"))?;
            if !case.unsteady_columns.is_empty() {
                clear_columns(&mut stored, &case.unsteady_columns);
                clear_columns(&mut result.outputs, &case.unsteady_columns);
            }
            let different = differences(&stored, &result.outputs, case.tolerance);
            if different.is_empty() {
                println!("ok       {name}");
            } else {
                println!("DRIFT    {name}");
                for line in different {
                    println!("           {line}");
                }
                drifted.push(name);
            }
        } else {
            store(&dir, &case, tool, &result)?;
            println!(
                "wrote    {name}  (exit {}, {} files)",
                result
                    .exit_code
                    .map_or("signal".to_string(), |c| c.to_string()),
                result.outputs.len()
            );
        }
    }

    ensure!(ran > 0, "no golden case matched");
    if !drifted.is_empty() {
        bail!(
            "{} case(s) differ from the stored output: {}",
            drifted.len(),
            drifted.join(", ")
        );
    }
    Ok(())
}

/// Reads `reference-tools/manifest.toml`.
pub(crate) fn manifest(root: &Path) -> Result<Manifest> {
    toml::from_str(
        &fs::read_to_string(root.join("reference-tools/manifest.toml"))
            .context("reading reference-tools/manifest.toml")?,
    )
    .context("parsing reference-tools/manifest.toml")
}

/// `docker run` for a pinned tool: no network, removed afterwards, the caller's user.
pub(crate) fn docker(tool: &Tool) -> Command {
    let mut docker = Command::new("docker");
    docker
        .args(["run", "--rm", "--interactive", "--network", "none"])
        .args(["--platform", &tool.platform]);
    if let Some(user) = host_user() {
        docker.args(["--user", &user]);
    }
    for (name, value) in &tool.environment {
        docker.args(["--env", &format!("{name}={value}")]);
    }
    docker
}

/// Makes sure the image of a tool is present before a container is started from
/// it. `docker run` would fetch it too, but it reports that on standard error,
/// where it would be taken for output of the tool.
pub(crate) fn ensure_image(tool: &Tool) -> Result<()> {
    static PRESENT: std::sync::Mutex<std::collections::BTreeSet<String>> =
        std::sync::Mutex::new(std::collections::BTreeSet::new());
    let image = image(tool);
    let mut present = PRESENT.lock().expect("no panic while the lock is held");
    if present.contains(&image) {
        return Ok(());
    }
    let found = Command::new("docker")
        .args(["image", "inspect", &image])
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .status()
        .context("starting docker")?
        .success();
    if !found {
        println!("pulling  {image}");
        let pulled = Command::new("docker")
            .args(["pull", "--quiet", "--platform", &tool.platform, &image])
            .stdout(Stdio::null())
            .status()
            .context("starting docker")?;
        ensure!(pulled.success(), "docker could not pull {image}");
    }
    present.insert(image);
    Ok(())
}

/// The image of a tool, as given to Docker.
pub(crate) fn image(tool: &Tool) -> String {
    format!("{}@{}", tool.image, tool.digest)
}

/// Whether two lines are the same, but for numbers within the tolerance in the
/// fields between their tabs.
fn same_line(stored: &[u8], now: &[u8], tolerance: Option<f64>) -> bool {
    if stored == now {
        return true;
    }
    let (Some(tolerance), Ok(stored), Ok(now)) = (
        tolerance,
        std::str::from_utf8(stored),
        std::str::from_utf8(now),
    ) else {
        return false;
    };
    stored.split('\t').count() == now.split('\t').count()
        && stored.split('\t').zip(now.split('\t')).all(|(a, b)| {
            a == b
                || match (a.parse::<f64>(), b.parse::<f64>()) {
                    (Ok(a), Ok(b)) => {
                        a.is_finite()
                            && b.is_finite()
                            && (a - b).abs() <= tolerance * a.abs().max(1.0)
                    }
                    _ => false,
                }
        })
}

/// Sorts the lines of every file after its first line.
fn sort_lines(outputs: &mut Outputs) {
    for content in outputs.values_mut() {
        let mut lines: Vec<&[u8]> = content.split_inclusive(|byte| *byte == b'\n').collect();
        if let Some(rows) = lines.get_mut(1..) {
            rows.sort_unstable();
        }
        *content = lines.concat();
    }
}

/// Empties the named columns of every comma-separated file, but for the line
/// with their names.
fn clear_columns(outputs: &mut Outputs, names: &[String]) {
    for content in outputs.values_mut() {
        let text = String::from_utf8_lossy(content).into_owned();
        let Some((header, rows)) = text.split_once('\n') else {
            continue;
        };
        let cleared: Vec<bool> = header
            .split(',')
            .map(|column| names.iter().any(|name| name == column))
            .collect();
        let mut out = format!("{header}\n");
        for row in rows.split_inclusive('\n') {
            let fields: Vec<&str> = row
                .split(',')
                .enumerate()
                .map(|(at, field)| match cleared.get(at) {
                    Some(true) => "",
                    _ => field,
                })
                .collect();
            out.push_str(&fields.join(","));
        }
        *content = out.into_bytes();
    }
}

/// How the files a tool wrote now differ from the stored ones, one line per file.
fn differences(stored: &Outputs, now: &Outputs, tolerance: Option<f64>) -> Vec<String> {
    let clip = |line: &[u8]| -> String {
        let text = String::from_utf8_lossy(line);
        let mut shown: String = text.chars().take(160).collect();
        if shown.len() < text.len() {
            shown.push('…');
        }
        shown
    };
    let mut lines = Vec::new();
    for (name, old) in stored {
        match now.get(name) {
            None => lines.push(format!("{name}: stored, but not written now")),
            Some(new) if new != old => {
                let mut old_lines = old.split(|byte| *byte == b'\n');
                let mut new_lines = new.split(|byte| *byte == b'\n');
                let mut number = 0;
                loop {
                    number += 1;
                    match (old_lines.next(), new_lines.next()) {
                        (Some(a), Some(b)) if same_line(a, b, tolerance) => {}
                        (None, None) => break,
                        (a, b) => {
                            let show = |line: Option<&[u8]>| {
                                line.map_or("(the file ends)".to_string(), |l| {
                                    format!("`{}`", clip(l))
                                })
                            };
                            lines.push(format!(
                                "{name}: line {number} was {} and is {}",
                                show(a),
                                show(b)
                            ));
                            break;
                        }
                    }
                }
            }
            Some(_) => {}
        }
    }
    for name in now.keys() {
        if !stored.contains_key(name) {
            lines.push(format!("{name}: written now, but not stored"));
        }
    }
    lines
}

struct CaseResult {
    command: Vec<String>,
    inputs_sha256: BTreeMap<String, String>,
    exit_code: Option<i32>,
    files_written: Vec<String>,
    outputs: Outputs,
}

fn run_case(root: &Path, dir: &Path, name: &str, case: &Case, tool: &Tool) -> Result<CaseResult> {
    // The working directory lives under the repository so Docker can mount it on every host.
    let work = root
        .join("target/golden-work")
        .join(name.replace(['/', '\\'], "__"));
    if work.exists() {
        fs::remove_dir_all(&work)?;
    }
    fs::create_dir_all(&work)?;

    let mut inputs_sha256 = BTreeMap::new();
    for input in case.inputs.iter().chain(case.stdin.iter()) {
        let source = dir.join(input);
        let file_name = source
            .file_name()
            .with_context(|| format!("input `{input}` has no file name"))?
            .to_string_lossy()
            .into_owned();
        let bytes = fs::read(&source).with_context(|| format!("reading input {input}"))?;
        inputs_sha256.insert(file_name.clone(), hex(&Sha256::digest(&bytes)));
        fs::write(work.join(&file_name), bytes)?;
    }
    for input in &case.renamed_inputs {
        let bytes = fs::read(dir.join(&input.file))
            .with_context(|| format!("reading input {}", input.file))?;
        let target = work.join(&input.name);
        ensure!(
            target.starts_with(&work) && !input.name.split('/').any(|part| part == ".."),
            "input name `{}` leaves the working directory",
            input.name
        );
        if let Some(parent) = target.parent() {
            fs::create_dir_all(parent)?;
        }
        inputs_sha256.insert(input.name.clone(), hex(&Sha256::digest(&bytes)));
        fs::write(target, bytes)?;
    }

    ensure_image(tool)?;
    let mut docker = docker(tool);
    docker
        .arg("--volume")
        .arg(format!("{}:/work", work.display()))
        .args(["--workdir", "/work"]);
    let command: Vec<String> = tool.command.iter().chain(&case.args).cloned().collect();
    docker.arg(image(tool)).args(&command);

    match &case.stdin {
        Some(input) => {
            let file_name = Path::new(input).file_name().expect("checked above");
            docker.stdin(fs::File::open(work.join(file_name))?);
        }
        None => {
            docker.stdin(Stdio::null());
        }
    }
    let output = docker.output().context("starting docker")?;
    // Docker itself reports its own failures with 125 to 127.
    if matches!(output.status.code(), Some(125..=127)) {
        bail!(
            "docker could not run the container: {}",
            String::from_utf8_lossy(&output.stderr)
        );
    }

    let mut outputs = Outputs::new();
    let mut files_written = Vec::new();
    if let Some(output_dir) = &case.output_dir {
        let base = work.join(output_dir);
        if base.is_dir() {
            for (path, bytes) in read_tree(&base)? {
                files_written.push(path.clone());
                if !tool.ignore.iter().any(|suffix| path.ends_with(suffix)) {
                    outputs.insert(path, bytes);
                }
            }
        }
    }
    if let Some(stdout_file) = &case.stdout_file {
        outputs.insert(stdout_file.clone(), output.stdout.clone());
    }
    if case.keep_streams {
        outputs.insert("_stdout.txt".into(), output.stdout);
        outputs.insert("_stderr.txt".into(), output.stderr);
    }

    Ok(CaseResult {
        command,
        inputs_sha256,
        exit_code: output.status.code(),
        files_written,
        outputs,
    })
}

fn store(dir: &Path, case: &Case, tool: &Tool, result: &CaseResult) -> Result<()> {
    let expected = dir.join("expected");
    if expected.exists() {
        fs::remove_dir_all(&expected)?;
    }
    for (path, bytes) in &result.outputs {
        let target = expected.join(path);
        fs::create_dir_all(target.parent().expect("inside expected/"))?;
        fs::write(target, bytes)?;
    }
    // A case that writes nothing still gets its directory, so "no output" is recorded.
    fs::create_dir_all(&expected)?;

    let provenance = Provenance {
        description: &case.description,
        tool: &case.tool,
        tool_version: &tool.version,
        image: format!("{}@{} ({})", tool.image, tool.digest, tool.tag),
        platform: &tool.platform,
        runtime: tool.runtime.as_deref(),
        command: result.command.clone(),
        inputs_sha256: result.inputs_sha256.clone(),
        exit_code: result.exit_code,
        files_written: result.files_written.clone(),
        files_stored: result.outputs.keys().cloned().collect(),
        generated_utc: utc_now()?,
    };
    let mut json = serde_json::to_string_pretty(&provenance)?;
    json.push('\n');
    fs::write(dir.join("provenance.json"), json)?;
    Ok(())
}

/// All files below `dir`, by forward-slash relative path. Empty if `dir` is missing.
pub(crate) fn read_tree(dir: &Path) -> Result<Outputs> {
    fn walk(base: &Path, dir: &Path, out: &mut Outputs) -> Result<()> {
        for entry in fs::read_dir(dir)? {
            let path = entry?.path();
            if path.is_dir() {
                walk(base, &path, out)?;
            } else {
                let rel = path
                    .strip_prefix(base)?
                    .components()
                    .map(|c| c.as_os_str().to_string_lossy())
                    .collect::<Vec<_>>()
                    .join("/");
                out.insert(rel, fs::read(&path)?);
            }
        }
        Ok(())
    }
    let mut out = Outputs::new();
    if dir.is_dir() {
        walk(dir, dir, &mut out)?;
    }
    Ok(out)
}

fn find_cases(dir: &Path, out: &mut Vec<PathBuf>) -> Result<()> {
    if !dir.is_dir() {
        return Ok(());
    }
    if dir.join("case.toml").is_file() {
        out.push(dir.to_path_buf());
        return Ok(());
    }
    for entry in fs::read_dir(dir)? {
        let path = entry?.path();
        if path.is_dir() {
            find_cases(&path, out)?;
        }
    }
    Ok(())
}

pub(crate) fn repo_root() -> Result<PathBuf> {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .map(Path::to_path_buf)
        .context("xtask has no parent directory")
}

pub(crate) fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

/// `uid:gid` of the caller, so files written through the mount are not owned by root on Linux.
pub(crate) fn host_user() -> Option<String> {
    let id = |flag| {
        let out = Command::new("id").arg(flag).output().ok()?;
        out.status
            .success()
            .then(|| String::from_utf8_lossy(&out.stdout).trim().to_string())
    };
    Some(format!("{}:{}", id("-u")?, id("-g")?))
}

pub(crate) fn utc_now() -> Result<String> {
    let out = Command::new("date")
        .args(["-u", "+%Y-%m-%dT%H:%M:%SZ"])
        .output()
        .context("running `date`")?;
    Ok(String::from_utf8_lossy(&out.stdout).trim().to_string())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_drift_names_the_file_and_the_first_line_that_changed() {
        let tree = |files: &[(&str, &str)]| -> Outputs {
            files
                .iter()
                .map(|(name, text)| ((*name).to_string(), text.as_bytes().to_vec()))
                .collect()
        };
        let stored = tree(&[
            ("a.txt", "x\ny\nz\n"),
            ("b.txt", "1\n"),
            ("c.txt", "same\n"),
        ]);
        assert!(differences(&stored, &stored, None).is_empty());
        let now = tree(&[
            ("a.txt", "x\nY\nz\n"),
            ("c.txt", "same\n"),
            ("d.txt", "new\n"),
        ]);
        assert_eq!(
            differences(&stored, &now, None),
            [
                "a.txt: line 2 was `y` and is `Y`",
                "b.txt: stored, but not written now",
                "d.txt: written now, but not stored",
            ]
        );
        // One file is the beginning of the other.
        let longer = tree(&[
            ("a.txt", "x\ny\nz\nmore"),
            ("b.txt", "1\n"),
            ("c.txt", "same\n"),
        ]);
        assert_eq!(
            differences(&stored, &longer, None),
            ["a.txt: line 4 was `` and is `more`"]
        );
        let shorter = tree(&[("a.txt", "x\ny"), ("b.txt", "1\n"), ("c.txt", "same\n")]);
        assert_eq!(
            differences(&stored, &shorter, None),
            ["a.txt: line 3 was `z` and is (the file ends)"]
        );
    }

    #[test]
    fn sorting_keeps_the_header_first() {
        let mut outputs = Outputs::from([
            ("a.csv".to_string(), b"name,x\nb,1\na,2\n".to_vec()),
            ("empty".to_string(), Vec::new()),
        ]);
        sort_lines(&mut outputs);
        assert_eq!(outputs["a.csv"], b"name,x\na,2\nb,1\n");
        assert!(outputs["empty"].is_empty());
    }

    #[test]
    fn a_column_can_be_left_out_of_the_comparison_and_no_other_is() {
        let file = |text: &str| Outputs::from([("a.csv".to_string(), text.as_bytes().to_vec())]);
        let names = ["p_stdev".to_string()];
        let compare = |a: &str, b: &str| {
            let (mut a, mut b) = (file(a), file(b));
            clear_columns(&mut a, &names);
            clear_columns(&mut b, &names);
            differences(&a, &b, None).len()
        };
        let stored = "name,p,p_stdev,q\na,1,0.1,2\nb,1,0.2,2\n";
        assert_eq!(compare(stored, "name,p,p_stdev,q\na,1,0.7,2\nb,1,9,2\n"), 0);
        assert_eq!(
            compare(stored, "name,p,p_stdev,q\na,1,0.1,2\nb,1,0.2,3\n"),
            1
        );
        assert_eq!(
            compare(stored, "name,p,p_stdev,q\na,3,0.1,2\nb,1,0.2,2\n"),
            1
        );
        assert_eq!(
            compare(stored, "name,p,p_error,q\na,1,0.1,2\nb,1,0.2,2\n"),
            1
        );
    }

    #[test]
    fn numbers_may_differ_by_the_tolerance_of_a_case_and_nothing_else_may() {
        let stored = b"pmat\thky85\t0.0016339487999999128\t-1120.095197823754";
        let near = b"pmat\thky85\t0.001633948799999916\t-1120.0951978237552";
        assert!(!same_line(stored, near, None));
        assert!(same_line(stored, near, Some(1e-11)));
        for other in [
            "pmat\thky85\t0.0016339488999999128\t-1120.095197823754",
            "pmat\thky85\t0.0016339487999999128\t-1120.0951979",
            "pmat\tjukes\t0.0016339487999999128\t-1120.095197823754",
            "pmat\thky85\t0.0016339487999999128",
            "pmat\thky85\t0.0016339487999999128\tNaN",
            "pmat\thky85\t0.0016339487999999128\t-Inf",
        ] {
            assert!(!same_line(stored, other.as_bytes(), Some(1e-11)), "{other}");
        }
        assert!(!same_line(b"-Inf", b"-1120", Some(1e-11)));
        assert!(!same_line(b"496", b"497", Some(1e-11)));

        let file = |text: &str| Outputs::from([("a.txt".to_string(), text.as_bytes().to_vec())]);
        assert!(
            differences(
                &file("1\n0.5\n"),
                &file("1\n0.5000000000000001\n"),
                Some(1e-11)
            )
            .is_empty()
        );
        assert_eq!(
            differences(
                &file("1\n0.5\n"),
                &file("1\n0.5000000000000001\n2\n"),
                Some(1e-11)
            ),
            ["a.txt: line 3 was `` and is `2`"]
        );
    }
}
