//! The small benchmark: this tool and the original, timed with hyperfine on the
//! same files, natively and one after the other.
//!
//! `benchmarks/small.toml` names the inputs, the commands and the native build
//! of the original tool. A result is kept only when the output of a command
//! that claims to equal the original's does equal it. `--record` appends the
//! result to `benchmarks/small-history.tsv`, so that a later run can be set
//! against it, and rewrites `benchmarks/small-latest.md`.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use anyhow::{Context, Result, ensure};
use serde::Deserialize;

use crate::golden;

const MANIFEST: &str = "benchmarks/small.toml";
const HISTORY: &str = "benchmarks/small-history.tsv";
const LATEST: &str = "benchmarks/small-latest.md";

/// Column names of the history file.
const COLUMNS: [&str; 15] = [
    "date",
    "commit",
    "machine",
    "os",
    "input",
    "command",
    "version",
    "runs",
    "mean_s",
    "stddev_s",
    "min_s",
    "max_s",
    "user_s",
    "system_s",
    "peak_rss_bytes",
];

/// `benchmarks/small.toml`.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Manifest {
    warmup: u32,
    runs: u32,
    regression_percent: f64,
    original: Original,
    input: Vec<Input>,
    command: Vec<Cmd>,
}

/// The original tool and where its native build comes from.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Original {
    name: String,
    version: String,
    /// Key of `reference-tools/manifest.toml`.
    tool: String,
    jar: Download,
    runtime: Vec<Runtime>,
}

/// A file to download and verify.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Download {
    /// Directory below `data/cache/tools`.
    id: String,
    file: String,
    url: String,
    sha256: String,
}

/// A Java runtime for one platform.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Runtime {
    id: String,
    name: String,
    /// `std::env::consts::OS` of the platform it runs on.
    os: String,
    /// `std::env::consts::ARCH` of the platform it runs on.
    arch: String,
    file: String,
    url: String,
    sha256: String,
    /// The `java` program inside the unpacked archive.
    java: String,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Input {
    id: String,
    /// `data/<dataset>/<file>`.
    file: String,
    description: String,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Cmd {
    id: String,
    /// The original tool; left out by `--without-original`.
    #[serde(default)]
    original: bool,
    argv: Vec<String>,
    /// The command whose output folder this one has to reproduce.
    same_output_as: Option<String>,
    note: String,
}

/// What `cargo xtask bench` was asked to do.
pub struct Options {
    /// Append to the history and rewrite the latest result.
    pub record: bool,
    /// Fail when this tool is slower than its last record by more than the manifest allows.
    pub check: bool,
    /// Leave the original tool out.
    pub without_original: bool,
    /// A Java runtime to use instead of the pinned one.
    pub java: Option<PathBuf>,
    /// Timed runs per command, instead of the manifest's.
    pub runs: Option<u32>,
}

/// One row of the history: a command on an input.
#[derive(Clone, Debug, PartialEq)]
struct Row {
    date: String,
    commit: String,
    machine: String,
    os: String,
    input: String,
    command: String,
    version: String,
    runs: u32,
    mean: f64,
    stddev: f64,
    min: f64,
    max: f64,
    user: f64,
    system: f64,
    peak_rss: u64,
}

impl Row {
    fn to_line(&self) -> String {
        [
            self.date.clone(),
            self.commit.clone(),
            self.machine.clone(),
            self.os.clone(),
            self.input.clone(),
            self.command.clone(),
            self.version.clone(),
            self.runs.to_string(),
            format!("{:.4}", self.mean),
            format!("{:.4}", self.stddev),
            format!("{:.4}", self.min),
            format!("{:.4}", self.max),
            format!("{:.4}", self.user),
            format!("{:.4}", self.system),
            self.peak_rss.to_string(),
        ]
        .join("\t")
    }

    fn from_line(line: &str) -> Result<Self> {
        let fields: Vec<&str> = line.split('\t').collect();
        ensure!(
            fields.len() == COLUMNS.len(),
            "a history row has {} fields, not {}",
            fields.len(),
            COLUMNS.len()
        );
        let number = |index: usize| -> Result<f64> {
            fields[index]
                .parse()
                .with_context(|| format!("`{}` in column {}", fields[index], COLUMNS[index]))
        };
        Ok(Self {
            date: fields[0].into(),
            commit: fields[1].into(),
            machine: fields[2].into(),
            os: fields[3].into(),
            input: fields[4].into(),
            command: fields[5].into(),
            version: fields[6].into(),
            runs: fields[7].parse().context("column runs")?,
            mean: number(8)?,
            stddev: number(9)?,
            min: number(10)?,
            max: number(11)?,
            user: number(12)?,
            system: number(13)?,
            peak_rss: fields[14].parse().context("column peak_rss_bytes")?,
        })
    }
}

/// The rows of a history file, oldest first.
fn parse_history(text: &str) -> Result<Vec<Row>> {
    let mut lines = text.lines();
    match lines.next() {
        None => return Ok(Vec::new()),
        Some(header) => ensure!(
            header == COLUMNS.join("\t"),
            "the history does not start with its column names"
        ),
    }
    lines
        .filter(|line| !line.is_empty())
        .enumerate()
        .map(|(index, line)| Row::from_line(line).with_context(|| format!("row {}", index + 1)))
        .collect()
}

/// The last record of the same command on the same input and machine.
fn last_record<'a>(history: &'a [Row], row: &Row) -> Option<&'a Row> {
    history.iter().rev().find(|old| {
        old.machine == row.machine && old.input == row.input && old.command == row.command
    })
}

/// How much slower a run is than a record, in percent of the record; negative when faster.
fn change_percent(now: f64, record: f64) -> f64 {
    (now / record - 1.0) * 100.0
}

/// Fills the placeholders of a command line.
fn fill(argv: &[String], values: &BTreeMap<&str, String>) -> Result<Vec<String>> {
    argv.iter()
        .map(|arg| {
            let mut filled = arg.clone();
            for (name, value) in values {
                filled = filled.replace(&format!("{{{name}}}"), value);
            }
            ensure!(
                !filled.contains('{') && !filled.contains('}'),
                "`{arg}` has a placeholder that is not known"
            );
            ensure!(
                !filled.is_empty()
                    && !filled.contains(char::is_whitespace)
                    && !filled.contains(['\'', '"', '\\']),
                "`{filled}` cannot be given to hyperfine without a shell"
            );
            Ok(filled)
        })
        .collect()
}

fn validate(manifest: &Manifest, data: &BTreeMap<String, Option<String>>) -> Result<()> {
    ensure!(
        manifest.runs >= 5,
        "at least five timed runs (PLAN.md, section 11)"
    );
    ensure!(
        manifest.regression_percent > 0.0,
        "regression_percent has to be positive"
    );
    ensure!(
        !manifest.input.is_empty() && !manifest.command.is_empty(),
        "nothing to measure"
    );
    let plain = |name: &str| {
        !name.is_empty()
            && name
                .chars()
                .all(|c| c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-'))
    };
    for input in &manifest.input {
        ensure!(
            plain(&input.id),
            "input id `{}` is not a plain name",
            input.id
        );
        ensure!(
            !input.description.is_empty(),
            "input `{}` has no description",
            input.id
        );
        let file = input
            .file
            .strip_prefix("data/")
            .with_context(|| format!("input `{}` is not below data/", input.id))?;
        ensure!(
            data.contains_key(file),
            "`{}` is not a file of data/datasets.toml",
            input.file
        );
    }
    let ids: Vec<&str> = manifest.command.iter().map(|c| c.id.as_str()).collect();
    for (index, command) in manifest.command.iter().enumerate() {
        ensure!(
            plain(&command.id),
            "command id `{}` is not a plain name",
            command.id
        );
        ensure!(
            !ids[..index].contains(&command.id.as_str()),
            "command `{}` is listed twice",
            command.id
        );
        ensure!(
            !command.note.is_empty(),
            "command `{}` has no note",
            command.id
        );
        if let Some(other) = &command.same_output_as {
            ensure!(
                ids[..index].contains(&other.as_str()),
                "command `{}`: `{other}` has to be listed before it",
                command.id
            );
        }
        let values: BTreeMap<&str, String> = ["java", "jar", "binary", "input", "out"]
            .into_iter()
            .map(|name| (name, "x".to_string()))
            .collect();
        fill(&command.argv, &values).with_context(|| format!("command `{}`", command.id))?;
    }
    for digest in std::iter::once(&manifest.original.jar.sha256)
        .chain(manifest.original.runtime.iter().map(|r| &r.sha256))
    {
        ensure!(
            digest.len() == 64 && digest.chars().all(|c| c.is_ascii_hexdigit()),
            "`{digest}` is not a SHA-256"
        );
    }
    Ok(())
}

fn sha256(path: &Path) -> Result<String> {
    use sha2::{Digest, Sha256};
    use std::io::Read;
    let mut file = fs::File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let mut hasher = Sha256::new();
    let mut buffer = vec![0; 1 << 20];
    loop {
        let read = file.read(&mut buffer)?;
        if read == 0 {
            break;
        }
        hasher.update(&buffer[..read]);
    }
    Ok(golden::hex(&hasher.finalize()))
}

/// Downloads a file into `data/cache/tools/<id>/` unless it is there, and checks it either way.
fn fetch(tools: &Path, id: &str, file: &str, url: &str, digest: &str) -> Result<PathBuf> {
    let directory = tools.join(id);
    fs::create_dir_all(&directory)?;
    let target = directory.join(file);
    if !target.is_file() {
        println!("fetching {url}");
        let part = directory.join(format!("{file}.part"));
        let status = Command::new("curl")
            .args([
                "--fail",
                "--location",
                "--silent",
                "--show-error",
                "--retry",
                "5",
            ])
            .arg("--output")
            .arg(&part)
            .arg(url)
            .status()
            .context("running curl")?;
        ensure!(status.success(), "curl failed for {url}");
        fs::rename(&part, &target)?;
    }
    let found = sha256(&target)?;
    ensure!(
        found == digest,
        "{} has SHA-256 {found}, not {digest}; remove it to download it again",
        target.display()
    );
    Ok(target)
}

/// The `java` program to time the original with, and what to call it in the report.
fn java(manifest: &Manifest, tools: &Path, given: Option<&Path>) -> Result<(PathBuf, String)> {
    if let Some(path) = given {
        let version = Command::new(path)
            .arg("-version")
            .output()
            .with_context(|| format!("starting {}", path.display()))?;
        let name = String::from_utf8_lossy(&version.stderr)
            .lines()
            .next()
            .unwrap_or("unknown runtime")
            .to_string();
        return Ok((path.to_path_buf(), name));
    }
    let runtime = manifest
        .original
        .runtime
        .iter()
        .find(|r| r.os == std::env::consts::OS && r.arch == std::env::consts::ARCH)
        .with_context(|| {
            format!(
                "{MANIFEST} pins no Java runtime for {} on {}; give one with --java, or leave the original out with --without-original",
                std::env::consts::OS,
                std::env::consts::ARCH
            )
        })?;
    let archive = fetch(
        tools,
        &runtime.id,
        &runtime.file,
        &runtime.url,
        &runtime.sha256,
    )?;
    let program = tools.join(&runtime.id).join(&runtime.java);
    if !program.is_file() {
        let status = Command::new("tar")
            .arg("-xzf")
            .arg(&archive)
            .arg("-C")
            .arg(tools.join(&runtime.id))
            .status()
            .context("running tar")?;
        ensure!(status.success(), "unpacking {} failed", archive.display());
    }
    ensure!(program.is_file(), "{} is not in the archive", runtime.java);
    Ok((program, runtime.name.clone()))
}

/// The first line a command prints, or `unknown`.
fn first_line(program: &str, args: &[&str]) -> String {
    Command::new(program)
        .args(args)
        .output()
        .ok()
        .filter(|output| output.status.success())
        .and_then(|output| {
            String::from_utf8_lossy(&output.stdout)
                .lines()
                .next()
                .map(|line| line.trim().to_string())
        })
        .filter(|line| !line.is_empty())
        .unwrap_or_else(|| "unknown".to_string())
}

/// Processor, cores, memory and system of this machine.
struct Machine {
    processor: String,
    cores: String,
    memory_gb: String,
    os: String,
}

impl Machine {
    fn of_this_host() -> Self {
        let gigabytes = |bytes: &str| {
            bytes.parse::<f64>().map_or("unknown".to_string(), |b| {
                format!("{:.0}", b / f64::from(1 << 30))
            })
        };
        if cfg!(target_os = "macos") {
            Self {
                processor: first_line("sysctl", &["-n", "machdep.cpu.brand_string"]),
                cores: first_line("sysctl", &["-n", "hw.ncpu"]),
                memory_gb: gigabytes(&first_line("sysctl", &["-n", "hw.memsize"])),
                os: format!("macOS {}", first_line("sw_vers", &["-productVersion"])),
            }
        } else {
            let processor = fs::read_to_string("/proc/cpuinfo")
                .ok()
                .and_then(|text| {
                    text.lines()
                        .find(|line| line.starts_with("model name"))
                        .and_then(|line| line.split(':').nth(1))
                        .map(|name| name.trim().to_string())
                })
                .unwrap_or_else(|| "unknown".to_string());
            let memory = fs::read_to_string("/proc/meminfo")
                .ok()
                .and_then(|text| {
                    text.lines()
                        .find(|line| line.starts_with("MemTotal"))
                        .and_then(|line| line.split_whitespace().nth(1))
                        .and_then(|kb| kb.parse::<f64>().ok())
                })
                .map_or("unknown".to_string(), |kb| {
                    format!("{:.0}", kb / f64::from(1 << 20))
                });
            Self {
                processor,
                cores: first_line("nproc", &[]),
                memory_gb: memory,
                os: first_line("uname", &["-sr"]),
            }
        }
    }
}

/// The summary of one quantity in hyperfine's JSON.
#[derive(Deserialize, Debug)]
struct Summary {
    mean: f64,
    stddev: Option<f64>,
    min: f64,
    max: f64,
}

/// `results[0].summary` of hyperfine 2.
#[derive(Deserialize, Debug)]
struct Measured {
    time_wall_clock: Summary,
    time_user: Summary,
    time_system: Summary,
    memory_peak_resident: Summary,
}

/// Reads what hyperfine exported for one command.
fn measured(json: &str) -> Result<Measured> {
    let value: serde_json::Value = serde_json::from_str(json)?;
    let summary = value
        .pointer("/results/0/summary")
        .context("hyperfine's export has no results[0].summary; version 2 is needed")?;
    Ok(serde_json::from_value(summary.clone())?)
}

/// Peak resident memory of one run under `/usr/bin/time -l`, in bytes. macOS only.
fn peak_by_time(directory: &Path, argv: &[String]) -> Option<u64> {
    if !cfg!(target_os = "macos") {
        return None;
    }
    let output = Command::new("/usr/bin/time")
        .arg("-l")
        .args(argv)
        .current_dir(directory)
        .stdin(Stdio::null())
        .stdout(Stdio::null())
        .output()
        .ok()?;
    String::from_utf8_lossy(&output.stderr)
        .lines()
        .find(|line| line.contains("maximum resident set size"))
        .and_then(|line| line.split_whitespace().next()?.parse().ok())
}

fn megabytes(bytes: u64) -> String {
    #[allow(
        clippy::cast_precision_loss,
        reason = "a memory size, shown with one decimal"
    )]
    let mb = bytes as f64 / 1e6;
    format!("{mb:.1}")
}

fn seconds(value: f64) -> String {
    if value < 1.0 {
        format!("{value:.3}")
    } else {
        format!("{value:.2}")
    }
}

/// The table of one invocation, as Markdown.
fn table(rows: &[Row], original: Option<&str>) -> String {
    let mut text = String::from(
        "| Input | Command | Wall time, mean ± sd (s) | Min to max (s) | User (s) | System (s) | Peak memory (MB) | Times the original's wall time |\n| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |\n",
    );
    for row in rows {
        let base = original.and_then(|id| {
            rows.iter()
                .find(|other| other.input == row.input && other.command == id)
        });
        let ratio = match base {
            Some(base) if base.command != row.command => format!("{:.3}", row.mean / base.mean),
            Some(_) => "1".to_string(),
            None => "not measured".to_string(),
        };
        let _ = writeln!(
            text,
            "| `{}` | `{}` | {} ± {} | {} to {} | {} | {} | {} | {ratio} |",
            row.input,
            row.command,
            seconds(row.mean),
            seconds(row.stddev),
            seconds(row.min),
            seconds(row.max),
            seconds(row.user),
            seconds(row.system),
            megabytes(row.peak_rss),
        );
    }
    text
}

/// Runs the small benchmark.
#[allow(clippy::too_many_lines, reason = "one pass from manifest to report")]
pub fn run(options: &Options) -> Result<()> {
    let root = golden::repo_root()?;
    let manifest: Manifest = toml::from_str(
        &fs::read_to_string(root.join(MANIFEST)).with_context(|| format!("reading {MANIFEST}"))?,
    )
    .with_context(|| format!("parsing {MANIFEST}"))?;
    validate(&manifest, &crate::data::files()?).with_context(|| format!("in {MANIFEST}"))?;
    let ignore = &golden::manifest(&root)?
        .tools
        .get(&manifest.original.tool)
        .with_context(|| format!("no tool `{}` in the tool manifest", manifest.original.tool))?
        .ignore
        .clone();
    ensure!(
        !(options.record && options.runs.is_some()),
        "a record uses the number of runs of {MANIFEST}"
    );
    let runs = options.runs.unwrap_or(manifest.runs);

    let hyperfine = first_line("hyperfine", &["--version"]);
    ensure!(
        hyperfine.starts_with("hyperfine 2."),
        "hyperfine 2 is needed, for peak memory; found `{hyperfine}`"
    );
    for input in &manifest.input {
        let path = root
            .join("data/cache/datasets")
            .join(input.file.trim_start_matches("data/"));
        ensure!(
            path.is_file(),
            "{} is not downloaded; run `cargo xtask data fetch {}`",
            input.file,
            input.file.split('/').nth(1).unwrap_or_default()
        );
    }

    let status = Command::new(env!("CARGO"))
        .current_dir(&root)
        .args(["build", "--release", "--package", "damageprofiler-rs"])
        .status()
        .context("building damageprofiler-rs")?;
    ensure!(status.success(), "building damageprofiler-rs failed");

    // Everything is addressed relative to one directory, so that the paths in
    // the commands are short, hold no spaces and are the same for every tool.
    let work = root.join("benchmarks/work");
    if work.exists() {
        fs::remove_dir_all(&work)?;
    }
    fs::create_dir_all(work.join("out"))?;
    fs::create_dir_all(work.join("results"))?;
    let tools = root.join("data/cache/tools");
    fs::create_dir_all(&tools)?;
    link(&root.join("data/cache/datasets"), &work.join("data"))?;
    link(&tools, &work.join("tools"))?;
    let binary = format!("damageprofiler-rs{}", std::env::consts::EXE_SUFFIX);
    fs::copy(
        root.join("target/release").join(&binary),
        work.join(&binary),
    )?;
    let version = first_line(work.join(&binary).to_str().context("path")?, &["--version"]);
    let version = version.trim_start_matches("damageprofiler-rs ").to_string();

    let mut values: BTreeMap<&str, String> = BTreeMap::new();
    values.insert("binary", format!("./{binary}"));
    let mut runtime_name = None;
    if !options.without_original {
        let (program, name) = java(&manifest, &tools, options.java.as_deref())?;
        let jar = &manifest.original.jar;
        fetch(&tools, &jar.id, &jar.file, &jar.url, &jar.sha256)?;
        let program = match program.strip_prefix(&tools) {
            Ok(inside) => format!("tools/{}", inside.display()),
            Err(_) => program.display().to_string(),
        };
        values.insert("java", program);
        values.insert("jar", format!("tools/{}/{}", jar.id, jar.file));
        runtime_name = Some(name);
    }

    let machine = Machine::of_this_host();
    let date = golden::utc_now()?;
    let date = date.split('T').next().unwrap_or(&date).to_string();
    let commit = {
        let head = first_line("git", &["rev-parse", "--short", "HEAD"]);
        let dirty = Command::new("git")
            .args(["status", "--porcelain", "--untracked-files=no"])
            .current_dir(&root)
            .output()
            .is_ok_and(|output| !output.stdout.is_empty());
        if dirty {
            format!("{head}+changes")
        } else {
            head
        }
    };

    let commands: Vec<&Cmd> = manifest
        .command
        .iter()
        .filter(|command| !(command.original && options.without_original))
        .collect();
    let mut rows = Vec::new();
    let mut lines = BTreeMap::new();
    let mut time_peaks = BTreeMap::new();
    for input in &manifest.input {
        for command in &commands {
            let out = format!("out/{}.{}", input.id, command.id);
            let mut values = values.clone();
            values.insert("input", input.file.clone());
            values.insert("out", out.clone());
            let argv = fill(&command.argv, &values)?;
            let export = work.join(format!("results/{}.{}.json", input.id, command.id));
            println!("timing   {} on {}", command.id, input.id);
            let status = Command::new("hyperfine")
                .current_dir(&work)
                .args(["--shell=none", "--style=basic"])
                .args(["--warmup", &manifest.warmup.to_string()])
                .args(["--runs", &runs.to_string()])
                .args(["--prepare", &format!("rm -rf {out}")])
                .arg("--export-json")
                .arg(&export)
                .arg(argv.join(" "))
                .stdout(Stdio::null())
                .status()
                .context("starting hyperfine")?;
            ensure!(
                status.success(),
                "`{}` failed under hyperfine",
                argv.join(" ")
            );
            let result = measured(&fs::read_to_string(&export)?)?;

            if let Some(other) = &command.same_output_as {
                let theirs = work.join(format!("out/{}.{other}", input.id));
                if theirs.is_dir() {
                    let mut expected = golden::read_tree(&theirs)?;
                    expected.retain(|name, _| !ignore.iter().any(|suffix| name.ends_with(suffix)));
                    let found = golden::read_tree(&work.join(&out))?;
                    ensure!(
                        !expected.is_empty() && expected == found,
                        "the output of `{}` on {} is not that of `{other}`; no figure is reported for it",
                        command.id,
                        input.id
                    );
                    println!(
                        "         output equals that of {other}: {} files",
                        expected.len()
                    );
                }
            }
            if let Some(peak) = peak_by_time(&work, &argv) {
                time_peaks.insert((input.id.clone(), command.id.clone()), peak);
            }
            lines.insert(
                command.id.clone(),
                argv.join(" ")
                    .replace(&input.file, "<input>")
                    .replace(&out, "<out>"),
            );
            #[allow(
                clippy::cast_possible_truncation,
                clippy::cast_sign_loss,
                reason = "bytes of memory, a whole positive number"
            )]
            rows.push(Row {
                date: date.clone(),
                commit: commit.clone(),
                machine: machine.processor.clone(),
                os: machine.os.clone(),
                input: input.id.clone(),
                command: command.id.clone(),
                version: if command.original {
                    manifest.original.version.clone()
                } else {
                    version.clone()
                },
                runs,
                mean: result.time_wall_clock.mean,
                stddev: result.time_wall_clock.stddev.unwrap_or(0.0),
                min: result.time_wall_clock.min,
                max: result.time_wall_clock.max,
                user: result.time_user.mean,
                system: result.time_system.mean,
                peak_rss: result.memory_peak_resident.max as u64,
            });
        }
    }

    let original_id = commands.iter().find(|c| c.original).map(|c| c.id.as_str());
    let results = table(&rows, original_id);
    println!("\n{results}");

    // Against the last record.
    let history_path = root.join(HISTORY);
    let history = match fs::read_to_string(&history_path) {
        Ok(text) => parse_history(&text).with_context(|| format!("in {HISTORY}"))?,
        Err(_) => Vec::new(),
    };
    let mut slower = Vec::new();
    for row in rows
        .iter()
        .filter(|row| Some(row.command.as_str()) != original_id)
    {
        if let Some(old) = last_record(&history, row) {
            let change = change_percent(row.mean, old.mean);
            println!(
                "{:<14} {:<10} {change:+.1} % against the record of {} ({})",
                row.input, row.command, old.date, old.commit
            );
            if change > manifest.regression_percent {
                slower.push(format!("{} on {}", row.command, row.input));
            }
        }
    }
    if options.check {
        ensure!(
            slower.is_empty(),
            "slower than the last record by more than {} %: {}",
            manifest.regression_percent,
            slower.join(", ")
        );
    }

    if options.record {
        let mut text = match fs::read_to_string(&history_path) {
            Ok(text) => text,
            Err(_) => format!("{}\n", COLUMNS.join("\t")),
        };
        for row in &rows {
            text.push_str(&row.to_line());
            text.push('\n');
        }
        fs::write(&history_path, text)?;

        let mut latest = String::new();
        writeln!(latest, "# Small benchmark, latest record\n")?;
        writeln!(
            latest,
            "Written by `cargo xtask bench --record` on {date}, from commit `{commit}`. Do not edit by hand. Every record is a row of [small-history.tsv](small-history.tsv); the method is in [README.md](README.md).\n"
        )?;
        writeln!(
            latest,
            "Machine: {}, {} cores, {} GB, {}. Timed with {hyperfine}: {} warm-up run and {runs} timed runs per command, one command at a time, the input in the page cache.\n",
            machine.processor, machine.cores, machine.memory_gb, machine.os, manifest.warmup
        )?;
        latest.push_str(&results);
        writeln!(latest, "\n## Inputs\n")?;
        for input in &manifest.input {
            writeln!(
                latest,
                "- `{}`: {}; `{}`",
                input.id, input.description, input.file
            )?;
        }
        writeln!(latest, "\n## Commands\n")?;
        for command in &commands {
            let tool = if command.original {
                format!(
                    "{} {} on {}",
                    manifest.original.name,
                    manifest.original.version,
                    runtime_name.as_deref().unwrap_or("an unnamed runtime")
                )
            } else {
                format!("damageprofiler-rs {version}")
            };
            writeln!(
                latest,
                "- `{}`, {tool}: `{}`. {}",
                command.id, lines[&command.id], command.note
            )?;
        }
        if original_id.is_none() {
            writeln!(
                latest,
                "\nThe original tool was left out of this record (`--without-original`): there is nothing to set this tool's times against, and the output of `legacy` was not compared with the original's in this run."
            )?;
        }
        if !time_peaks.is_empty() {
            writeln!(latest, "\n## Peak memory, checked\n")?;
            writeln!(
                latest,
                "One more run of each command under `/usr/bin/time -l`, next to the largest value hyperfine saw.\n"
            )?;
            writeln!(
                latest,
                "| Input | Command | hyperfine (MB) | time -l (MB) |\n| --- | --- | ---: | ---: |"
            )?;
            for row in &rows {
                if let Some(peak) = time_peaks.get(&(row.input.clone(), row.command.clone())) {
                    writeln!(
                        latest,
                        "| `{}` | `{}` | {} | {} |",
                        row.input,
                        row.command,
                        megabytes(row.peak_rss),
                        megabytes(*peak)
                    )?;
                }
            }
        }
        fs::write(root.join(LATEST), latest)?;
        println!(
            "appended {} rows to {HISTORY} and wrote {LATEST}",
            rows.len()
        );
    }
    Ok(())
}

#[cfg(unix)]
fn link(target: &Path, link: &Path) -> Result<()> {
    std::os::unix::fs::symlink(target, link)
        .with_context(|| format!("linking {} to {}", link.display(), target.display()))
}

#[cfg(not(unix))]
fn link(_target: &Path, _link: &Path) -> Result<()> {
    anyhow::bail!("the benchmark needs a system with symbolic links")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(machine: &str, input: &str, command: &str, date: &str, mean: f64) -> Row {
        Row {
            date: date.into(),
            commit: "abc1234".into(),
            machine: machine.into(),
            os: "macOS 27.2.1".into(),
            input: input.into(),
            command: command.into(),
            version: "0.0.0".into(),
            runs: 10,
            mean,
            stddev: 0.0123,
            min: mean * 0.9,
            max: mean * 1.1,
            user: mean * 0.95,
            system: 0.02,
            peak_rss: 3_637_248,
        }
    }

    #[test]
    fn the_committed_manifest_is_valid() {
        let root = golden::repo_root().unwrap();
        let manifest: Manifest =
            toml::from_str(&fs::read_to_string(root.join(MANIFEST)).unwrap()).unwrap();
        validate(&manifest, &crate::data::files().unwrap()).unwrap();
        // The jar is the one of the pinned container.
        let pinned = fs::read_to_string(root.join("reference-tools/manifest.toml")).unwrap();
        assert!(pinned.contains(&manifest.original.jar.sha256));
        assert!(
            golden::manifest(&root)
                .unwrap()
                .tools
                .contains_key(&manifest.original.tool)
        );
        // The history, if there is one, can be read.
        if let Ok(text) = fs::read_to_string(root.join(HISTORY)) {
            parse_history(&text).unwrap();
        }
    }

    #[test]
    fn a_history_row_survives_writing_and_reading() {
        let first = row("Apple M3 Max", "jk2067", "legacy", "2026-12-19", 0.1234);
        let second = row(
            "Apple M3 Max",
            "hg00096-chr20",
            "profile",
            "2026-12-20",
            4.5,
        );
        let text = format!(
            "{}\n{}\n{}\n",
            COLUMNS.join("\t"),
            first.to_line(),
            second.to_line()
        );
        let rows = parse_history(&text).unwrap();
        assert_eq!(rows.len(), 2);
        assert_eq!(rows[0].to_line(), first.to_line());
        assert_eq!(rows[1].command, "profile");
        assert!((rows[1].mean - 4.5).abs() < 1e-9);
        assert_eq!(rows[1].peak_rss, 3_637_248);

        assert!(parse_history("").unwrap().is_empty());
        assert!(parse_history("date\tcommit\n").is_err());
        let broken = format!("{}\nonly\tthree\tfields\n", COLUMNS.join("\t"));
        assert!(format!("{:#}", parse_history(&broken).unwrap_err()).contains("row 1"));
    }

    #[test]
    fn a_run_is_set_against_the_last_record_of_the_same_kind() {
        let history = vec![
            row("Apple M3 Max", "jk2067", "legacy", "2026-12-19", 0.10),
            row("Apple M3 Max", "jk2067", "profile", "2026-12-19", 0.20),
            row("Apple M3 Max", "jk2067", "legacy", "2026-12-21", 0.12),
            row("Another machine", "jk2067", "legacy", "2026-12-22", 9.0),
            row("Apple M3 Max", "hg00096-chr20", "legacy", "2026-12-22", 3.0),
        ];
        let now = row("Apple M3 Max", "jk2067", "legacy", "2026-12-23", 0.15);
        let last = last_record(&history, &now).unwrap();
        assert_eq!(last.date, "2026-12-21");
        assert!((change_percent(now.mean, last.mean) - 25.0).abs() < 1e-9);
        assert!((change_percent(0.06, 0.12) + 50.0).abs() < 1e-9);
        // Nothing to compare with on a machine or input without a record.
        assert!(last_record(&history, &row("New", "jk2067", "legacy", "x", 1.0)).is_none());
        assert!(last_record(&history, &row("Apple M3 Max", "other", "legacy", "x", 1.0)).is_none());
    }

    #[test]
    fn placeholders_are_filled_and_checked() {
        let values: BTreeMap<&str, String> = [
            ("binary", "./damageprofiler-rs".to_string()),
            ("input", "data/a/b.bam".to_string()),
            ("out", "out/a.legacy".to_string()),
        ]
        .into();
        let argv = |parts: &[&str]| parts.iter().map(|s| (*s).to_string()).collect::<Vec<_>>();
        assert_eq!(
            fill(
                &argv(&["{binary}", "legacy", "-i", "{input}", "-o", "{out}"]),
                &values
            )
            .unwrap(),
            [
                "./damageprofiler-rs",
                "legacy",
                "-i",
                "data/a/b.bam",
                "-o",
                "out/a.legacy"
            ]
        );
        // The original's placeholders are not known when it is left out.
        assert!(fill(&argv(&["{java}", "-jar", "{jar}"]), &values).is_err());
        assert!(fill(&argv(&["{binary}", "two words"]), &values).is_err());
        assert!(fill(&argv(&["{binary}", "it's"]), &values).is_err());
    }

    #[test]
    fn the_table_gives_times_against_the_original() {
        let rows = vec![
            row("m", "jk2067", "damageprofiler-1.1", "d", 2.0),
            row("m", "jk2067", "legacy", "d", 0.1),
            row("m", "jk2067", "profile", "d", 0.125),
        ];
        let text = table(&rows, Some("damageprofiler-1.1"));
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines.len(), 5);
        assert!(lines[2].ends_with("| 1 |"), "{}", lines[2]);
        assert!(
            lines[3].contains("| 0.100 ± 0.012 |") && lines[3].ends_with("| 0.050 |"),
            "{}",
            lines[3]
        );
        assert!(
            lines[4].ends_with("| 0.062 |") || lines[4].ends_with("| 0.063 |"),
            "{}",
            lines[4]
        );
        assert!(
            lines[2].contains("| 2.00 ± 0.012 | 1.80 to 2.20 |"),
            "{}",
            lines[2]
        );
        assert!(lines[2].contains("| 3.6 |"), "{}", lines[2]);
        // Without the original there is nothing to divide by.
        let alone = table(&rows[1..], None);
        assert!(alone.lines().nth(2).unwrap().ends_with("| not measured |"));
    }

    #[test]
    fn the_summary_of_hyperfine_is_read() {
        let json = r#"{"results": [{"command": "x", "summary": {
            "time_wall_clock": {"unit": "second", "count": 10, "mean": 3.64, "stddev": 0.02, "median": 3.63, "min": 3.61, "max": 3.70},
            "time_user": {"unit": "second", "count": 10, "mean": 3.6, "stddev": 0.02, "median": 3.6, "min": 3.5, "max": 3.7},
            "time_system": {"unit": "second", "count": 10, "mean": 0.03, "stddev": 0.0, "median": 0.03, "min": 0.03, "max": 0.04},
            "memory_peak_resident": {"unit": "byte", "count": 10, "mean": 3637248.0, "stddev": 0.0, "median": 3637248.0, "min": 3637248.0, "max": 3653632.0}
        }}]}"#;
        let result = measured(json).unwrap();
        assert!((result.time_wall_clock.mean - 3.64).abs() < 1e-9);
        assert!((result.memory_peak_resident.max - 3_653_632.0).abs() < 1e-9);
        // hyperfine 1 has no summary.
        let old = r#"{"results": [{"command": "x", "mean": 3.64}]}"#;
        assert!(format!("{:#}", measured(old).unwrap_err()).contains("version 2"));
    }
}
