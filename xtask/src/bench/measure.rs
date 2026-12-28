//! `cargo xtask bench run`: times the commands of the manifest with hyperfine
//! and keeps every single run in `benchmarks/results/measurements.jsonl`, one
//! line of JSON for each command, input and number of threads.

use std::collections::BTreeMap;
use std::fs;
use std::io::{Read as _, Write as _};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

use anyhow::{Context, Result, bail, ensure};
use serde::{Deserialize, Serialize};

use super::{
    Manifest, OURS, Programs, Settings, Step, compare, load, make_folder, make_input,
    missing_outputs, ready, with_threads,
};
use crate::golden;

const RESULTS: &str = "benchmarks/results";

pub struct Options {
    pub inputs: Vec<String>,
    pub threads: Option<u32>,
    pub again: bool,
    pub filter: Vec<String>,
}

/// One run of a command.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub(super) struct Run {
    pub(super) wall_s: f64,
    pub(super) cpu_s: f64,
    /// Largest resident set of any one process of the command.
    pub(super) peak_bytes: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub(super) enum Status {
    Ok,
    Failed,
    /// Stopped at `limit_minutes`.
    TimeLimit,
}

/// A line of `measurements.jsonl`.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub(super) struct Measurement {
    pub(super) command: String,
    pub(super) input: String,
    pub(super) threads: u32,
    pub(super) tool: String,
    /// For this tool, the commit; `+` after it if files had changed since.
    pub(super) version: String,
    pub(super) date: String,
    /// The lines that were timed.
    pub(super) prepare: Vec<String>,
    pub(super) run: Vec<String>,
    pub(super) status: Status,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) message: Option<String>,
    /// Load average of the machine over the minute before.
    pub(super) load: f64,
    /// Runs of the lines of `prepare` together, and of `run`.
    pub(super) prepare_runs: Vec<Run>,
    pub(super) runs: Vec<Run>,
}

impl Measurement {
    fn is_of(&self, command: &Step, input: &str, threads: u32) -> bool {
        self.command == command.id && self.input == input && self.threads == threads
    }
}

/// The middle value, or the mean of the two in the middle.
pub(super) fn median(mut values: Vec<f64>) -> Option<f64> {
    values.sort_by(f64::total_cmp);
    let middle = values.len() / 2;
    match values.len() {
        0 => None,
        n if n % 2 == 1 => Some(values[middle]),
        _ => Some(f64::midpoint(values[middle - 1], values[middle])),
    }
}

/// How often hyperfine runs a command whose first run took this long.
fn repeats(first_s: f64, settings: &Settings) -> u32 {
    let minutes = first_s / 60.0;
    if minutes >= f64::from(settings.single_minutes) {
        0
    } else if minutes >= f64::from(settings.long_minutes) {
        settings.long_runs
    } else {
        settings.runs
    }
}

/// The export of hyperfine 2.
#[derive(Deserialize)]
struct Export {
    schema_version: u32,
    results: Vec<ExportResult>,
}

#[derive(Deserialize)]
struct ExportResult {
    measurements: Vec<ExportRun>,
}

#[derive(Deserialize)]
struct ExportRun {
    time_wall_clock: Quantity,
    time_cpu: Quantity,
    memory_peak_resident: Quantity,
    exit_code: Option<i64>,
}

#[derive(Deserialize)]
struct Quantity {
    value: f64,
    unit: String,
}

impl Quantity {
    fn of(&self, unit: &str) -> Result<f64> {
        ensure!(
            self.unit == unit && self.value >= 0.0,
            "hyperfine gives {} {}, expected {unit}",
            self.value,
            self.unit
        );
        Ok(self.value)
    }
}

/// The runs, and the first exit code that is not 0. A run ended by a signal has none.
fn runs_of_export(json: &str) -> Result<(Vec<Run>, i64)> {
    let export: Export = serde_json::from_str(json).context("reading the export of hyperfine")?;
    ensure!(
        export.schema_version == 2 && export.results.len() == 1,
        "the export of hyperfine is not of version 2, or not of one command"
    );
    let measurements = &export.results[0].measurements;
    ensure!(!measurements.is_empty(), "hyperfine measured nothing");
    let code = measurements
        .iter()
        .map(|run| run.exit_code.unwrap_or(-1))
        .find(|code| *code != 0)
        .unwrap_or(0);
    let runs = measurements
        .iter()
        .map(|run| {
            Ok(Run {
                wall_s: run.time_wall_clock.of("second")?,
                cpu_s: run.time_cpu.of("second")?,
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                peak_bytes: run.memory_peak_resident.of("byte")? as u64,
            })
        })
        .collect::<Result<_>>()?;
    Ok((runs, code))
}

/// What a command left behind.
struct Measured {
    status: Status,
    message: Option<String>,
    prepare_runs: Vec<Run>,
    runs: Vec<Run>,
}

/// How the runs of a script ended.
enum Ended {
    Done(Vec<Run>),
    Not(Status, String),
}

/// The programs that measure, by their full paths: the commands see none of
/// the caller's own.
struct Harness<'a> {
    hyperfine: PathBuf,
    programs: &'a Programs,
    settings: &'a Settings,
}

impl Harness<'_> {
    /// Times `script` of the folder and stops everything at the limit.
    /// `clean` runs before each run, untimed.
    fn time(
        &self,
        tool: &str,
        folder: &Path,
        script: &str,
        runs: u32,
        clean: &str,
    ) -> Result<Ended> {
        let export = folder.join(format!("{script}.json"));
        if export.exists() {
            fs::remove_file(&export)?;
        }
        let log = fs::File::create(folder.join("hyperfine.log"))?;
        let mut command = Command::new(&self.hyperfine);
        command
            .args(["-N", "--style", "none", "--warmup", "0", "--ignore-failure"])
            .args(["--runs", &runs.to_string()])
            .args(["--prepare", clean, "--export-json"])
            .arg(&export)
            .arg(format!("/bin/bash -euo pipefail {script}"))
            .current_dir(folder)
            .env_clear()
            .envs(&self.programs.variables[tool])
            .stdin(Stdio::null())
            .stdout(log.try_clone()?)
            .stderr(log);
        // A group of its own, so that all programs of a pipe can be stopped.
        #[cfg(unix)]
        std::os::unix::process::CommandExt::process_group(&mut command, 0);
        let limit = Duration::from_secs(u64::from(self.settings.limit_minutes) * 60) * runs;
        let start = Instant::now();
        let mut child = command.spawn().context("starting hyperfine")?;
        let status = loop {
            if let Some(status) = child.try_wait()? {
                break status;
            }
            if start.elapsed() > limit {
                let _ = Command::new("/bin/kill")
                    .args(["-KILL", "--", &format!("-{}", child.id())])
                    .status();
                child.wait()?;
                let why = format!("stopped after {} minutes", self.settings.limit_minutes);
                return Ok(Ended::Not(Status::TimeLimit, why));
            }
            std::thread::sleep(Duration::from_millis(50));
        };
        ensure!(
            status.success() && export.exists(),
            "hyperfine failed: {}",
            reason(&fs::read(folder.join("hyperfine.log"))?)
        );
        let (runs, code) = runs_of_export(&fs::read_to_string(export)?)?;
        Ok(match code {
            0 => Ended::Done(runs),
            code => {
                let text = fs::read(folder.join(format!("{script}.stderr")))?;
                Ended::Not(
                    Status::Failed,
                    format!("exit code {code}: {}", reason(&text)),
                )
            }
        })
    }

    /// The first run of a script, and the runs that are measured.
    fn step(&self, tool: &str, folder: &Path, script: &str, clean: &str) -> Result<Ended> {
        let first = self.time(tool, folder, script, 1, clean)?;
        let Ended::Done(runs) = &first else {
            return Ok(first);
        };
        match repeats(runs[0].wall_s, self.settings) {
            0 => Ok(first),
            runs => self.time(tool, folder, script, runs, clean),
        }
    }

    /// Measures one command. Its folder keeps what the last run wrote.
    fn measure(
        &self,
        command: &Step,
        input: &Path,
        folder: &Path,
        threads: u32,
    ) -> Result<Measured> {
        make_folder(input, folder)?;
        for (name, lines) in [
            ("given.sh", &command.given),
            ("prepare.sh", &command.prepare),
            ("run.sh", &command.run),
        ] {
            // Its messages are kept, to say why a command failed.
            let mut text = format!("exec > {name}.stdout 2> {name}.stderr\n");
            for line in lines {
                text += &with_threads(line, threads);
                text.push('\n');
            }
            fs::write(folder.join(name), text)?;
        }
        // Both files of the input into the page cache.
        for name in ["reads.bam", "reference.fa"] {
            std::io::copy(
                &mut fs::File::open(folder.join(name))?,
                &mut std::io::sink(),
            )?;
        }
        if !command.given.is_empty()
            && let Ended::Not(_, why) = self.time(OURS, folder, "given.sh", 1, NOTHING)?
        {
            bail!("{}: `given` failed: {why}", command.id);
        }
        let mut measured = Measured {
            status: Status::Ok,
            message: None,
            prepare_runs: Vec::new(),
            runs: Vec::new(),
        };
        let mut steps = vec![("run.sh", EMPTY_OUT, &mut measured.runs)];
        if !command.prepare.is_empty() {
            steps.insert(0, ("prepare.sh", NOTHING, &mut measured.prepare_runs));
        }
        for (script, clean, runs) in steps {
            match self.step(&command.tool, folder, script, clean)? {
                Ended::Done(done) => *runs = done,
                Ended::Not(status, why) => {
                    measured.status = status;
                    measured.message = Some(why);
                    return Ok(measured);
                }
            }
        }
        if let Some(why) = missing_outputs(command, folder) {
            measured.status = Status::Failed;
            measured.message = Some(why);
            measured.runs.clear();
        }
        Ok(measured)
    }
}

/// The last lines a program wrote, on one line and not too long.
fn reason(text: &[u8]) -> String {
    let text = String::from_utf8_lossy(text);
    // An error of Java comes before the list of calls that led to it.
    let lines: Vec<&str> = text
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with("at "))
        .collect();
    let end = lines[lines.len().saturating_sub(3)..].join(" | ");
    end.chars().take(400).collect()
}

/// Empties `out` of the folder. It runs without a shell.
const EMPTY_OUT: &str = "/usr/bin/find out -mindepth 1 -delete";
/// For lines whose files are written anew by every run.
const NOTHING: &str = "/usr/bin/true";

/// What the measurements ran on. Nothing that names the machine or its owner.
#[derive(Debug, PartialEq, Serialize, Deserialize)]
pub(super) struct Machine {
    pub(super) model: String,
    pub(super) processor: String,
    pub(super) performance_cores: u32,
    pub(super) efficiency_cores: u32,
    pub(super) memory_bytes: u64,
    pub(super) storage: String,
    pub(super) system: String,
    pub(super) kernel: String,
    pub(super) hyperfine: String,
    pub(super) rustc: String,
}

fn text_of(program: &str, arguments: &[&str]) -> Result<String> {
    let output = Command::new(program)
        .args(arguments)
        .output()
        .with_context(|| format!("starting {program}"))?;
    ensure!(output.status.success(), "{program} failed");
    Ok(String::from_utf8_lossy(&output.stdout).trim().to_owned())
}

fn machine(hyperfine: &Path) -> Result<Machine> {
    let sysctl = |name: &str| text_of("/usr/sbin/sysctl", &["-n", name]);
    let storage = text_of("/usr/sbin/system_profiler", &["SPNVMeDataType"])?
        .lines()
        .find_map(|l| l.trim().strip_prefix("Model: ").map(str::to_owned))
        .context("no storage found")?;
    Ok(Machine {
        model: sysctl("hw.model")?,
        processor: sysctl("machdep.cpu.brand_string")?,
        performance_cores: sysctl("hw.perflevel0.physicalcpu")?.parse()?,
        efficiency_cores: sysctl("hw.perflevel1.physicalcpu")?.parse()?,
        memory_bytes: sysctl("hw.memsize")?.parse()?,
        storage,
        system: format!(
            "macOS {}",
            text_of("/usr/bin/sw_vers", &["-productVersion"])?
        ),
        kernel: format!("Darwin {}", text_of("/usr/bin/uname", &["-r"])?),
        hyperfine: text_of(&hyperfine.display().to_string(), &["--version"])?,
        rustc: text_of("rustc", &["--version"])?,
    })
}

fn load_average() -> Result<f64> {
    // `{ 1.50 2.00 2.10 }`
    text_of("/usr/sbin/sysctl", &["-n", "vm.loadavg"])?
        .split_whitespace()
        .nth(1)
        .and_then(|n| n.replace(',', ".").parse().ok())
        .context("reading the load average")
}

/// The commit of this repository, with `+` if the program's own files changed since.
fn commit(root: &Path) -> Result<String> {
    let git = |arguments: &[&str]| {
        let output = Command::new("git")
            .args(arguments)
            .current_dir(root)
            .output()
            .context("starting git")?;
        ensure!(output.status.success(), "git failed");
        Ok(String::from_utf8_lossy(&output.stdout).trim().to_owned())
    };
    let head = git(&["rev-parse", "--short=12", "HEAD"])?;
    let changed = git(&[
        "status",
        "--porcelain",
        "--",
        "crates",
        "Cargo.toml",
        "Cargo.lock",
    ])?;
    Ok(if changed.is_empty() { head } else { head + "+" })
}

pub(super) fn measurements(root: &Path) -> Result<Vec<Measurement>> {
    let path = root.join(RESULTS).join("measurements.jsonl");
    if !path.exists() {
        return Ok(Vec::new());
    }
    fs::read_to_string(&path)?
        .lines()
        .enumerate()
        .map(|(n, line)| {
            serde_json::from_str(line)
                .with_context(|| format!("{}, line {}", path.display(), n + 1))
        })
        .collect()
}

/// Writes the measurements, sorted, so that a new one changes one line.
fn save(root: &Path, all: &mut [Measurement]) -> Result<()> {
    all.sort_by(|a, b| (&a.command, &a.input, a.threads).cmp(&(&b.command, &b.input, b.threads)));
    let folder = root.join(RESULTS);
    fs::create_dir_all(&folder)?;
    let part = folder.join("measurements.part");
    let mut file = fs::File::create(&part)?;
    for one in all.iter() {
        writeln!(file, "{}", serde_json::to_string(one)?)?;
    }
    fs::rename(part, folder.join("measurements.jsonl"))?;
    Ok(())
}

/// The commands, inputs and threads to measure, in the order of the manifest.
fn cases<'a>(
    manifest: &'a Manifest,
    options: &'a Options,
) -> Result<Vec<(&'a Step, &'a str, u32)>> {
    let threads = options.threads.unwrap_or(manifest.settings.threads);
    ensure!(threads > 0, "at least one thread is needed");
    let is_there = |id: &str| manifest.input.iter().any(|i| i.id == id);
    for id in &options.inputs {
        ensure!(is_there(id), "there is no input `{id}`");
    }
    let mut cases = Vec::new();
    for command in &manifest.command {
        let wanted = options.filter.is_empty()
            || options.filter.iter().any(|text| command.id.contains(text));
        let threaded = command.run.iter().any(|l| l.contains("{threads}"));
        if !wanted || (threads > 1 && !threaded) {
            continue;
        }
        if options.inputs.is_empty() {
            let inputs = &manifest.tasks[&command.task].inputs;
            cases.extend(inputs.iter().map(|id| (command, id.as_str(), threads)));
        } else {
            cases.extend(
                options
                    .inputs
                    .iter()
                    .map(|id| (command, id.as_str(), threads)),
            );
        }
    }
    // One input after another, so that a tool and its counterpart run close together.
    let order: BTreeMap<&str, usize> = manifest
        .input
        .iter()
        .enumerate()
        .map(|(n, i)| (i.id.as_str(), n))
        .collect();
    cases.sort_by_key(|(_, input, _)| order[input]);
    ensure!(!cases.is_empty(), "nothing to measure");
    Ok(cases)
}

pub fn run(options: &Options) -> Result<()> {
    let root = golden::repo_root()?;
    let manifest = load(&root)?;
    let cases = cases(&manifest, options)?;
    let (places, programs) = ready(&root, &manifest)?;
    let hyperfine = text_of("/usr/bin/which", &["hyperfine"]).context("hyperfine 2 is needed")?;
    let harness = Harness {
        hyperfine: PathBuf::from(hyperfine),
        programs: &programs,
        settings: &manifest.settings,
    };
    let here = machine(&harness.hyperfine)?;
    let folder = root.join(RESULTS);
    fs::create_dir_all(&folder)?;
    let mut text = String::new();
    if let Ok(mut file) = fs::File::open(folder.join("machine.json")) {
        file.read_to_string(&mut text)?;
        let before: Machine = serde_json::from_str(&text)?;
        ensure!(
            before == here,
            "benchmarks/results/machine.json describes another machine or system; measurements \
             of the two cannot be mixed, so move the results away first"
        );
    } else {
        fs::write(
            folder.join("machine.json"),
            serde_json::to_string_pretty(&here)? + "\n",
        )?;
    }
    let version = commit(&root)?;
    let mut all = measurements(&root)?;
    let mut differ = 0;
    for (number, (command, input, threads)) in cases.iter().copied().enumerate() {
        let place = format!("[{}/{}]", number + 1, cases.len());
        if !options.again
            && all
                .iter()
                .any(|m| m.is_of(command, input, threads) && m.run == command.run)
        {
            println!("{place} {} on {input}: measured already", command.id);
            continue;
        }
        let made = make_input(&places, &programs, &manifest, input)?;
        let work = work_folder(&root, input, &command.id, threads);
        let load = load_average()?;
        let measured = harness.measure(command, &made, &work, threads)?;
        let one = Measurement {
            command: command.id.clone(),
            input: input.to_owned(),
            threads,
            tool: command.tool.clone(),
            version: if command.tool == OURS {
                version.clone()
            } else {
                manifest.tools[&command.tool].version.clone()
            },
            date: golden::utc_now()?,
            prepare: command.prepare.clone(),
            run: command.run.clone(),
            status: measured.status,
            message: measured.message,
            load,
            prepare_runs: measured.prepare_runs,
            runs: measured.runs,
        };
        println!("{place} {}", line_of(&one));
        all.retain(|m| !m.is_of(command, input, threads));
        all.push(one);
        save(&root, &mut all)?;
        differ += compare_ready(&root, &manifest, &programs, &all, command, input, threads)?;
    }
    ensure!(
        differ == 0,
        "{differ} outputs differ more than the manifest allows"
    );
    Ok(())
}

fn work_folder(root: &Path, input: &str, command: &str, threads: u32) -> PathBuf {
    root.join("benchmarks/work/run")
        .join(format!("{input}/{command}-{threads}"))
}

/// Compares a command that was just measured with its counterpart, or with
/// every command it is the counterpart of, if that one has succeeded too.
/// Returns how many differ too much.
fn compare_ready(
    root: &Path,
    manifest: &Manifest,
    programs: &Programs,
    all: &[Measurement],
    command: &Step,
    input: &str,
    threads: u32,
) -> Result<usize> {
    let succeeded = |id: &str| {
        all.iter().any(|m| {
            m.command == id && m.input == input && m.threads == threads && m.status == Status::Ok
        }) && work_folder(root, input, id, threads).exists()
    };
    let mut differ = 0;
    for theirs in &manifest.command {
        let Some(ours) = &theirs.counterpart else {
            continue;
        };
        if (theirs.id != command.id && *ours != command.id)
            || !succeeded(&theirs.id)
            || !succeeded(ours)
        {
            continue;
        }
        let folders = [&theirs.id, ours].map(|id| work_folder(root, input, id, threads));
        match compare::compare(programs, theirs, (&folders[0], &folders[1]), input, threads) {
            Ok(found) => {
                println!("    {}", found.line());
                differ += usize::from(!found.passes());
                compare::keep(root, found)?;
            }
            Err(why) => {
                println!("    NOT COMPARED {why:#}");
                differ += 1;
            }
        }
    }
    Ok(differ)
}

/// A measurement for the terminal.
fn line_of(one: &Measurement) -> String {
    let start = format!("{} on {}, {} threads:", one.command, one.input, one.threads);
    let wall = |runs: &[Run]| median(runs.iter().map(|r| r.wall_s).collect());
    match wall(&one.runs) {
        Some(seconds) => {
            let before = wall(&one.prepare_runs)
                .map(|s| format!(", after {s:.3} s to prepare"))
                .unwrap_or_default();
            let memory = one.runs.iter().map(|r| r.peak_bytes).max().unwrap_or(0) / (1 << 20);
            format!(
                "{start} {seconds:.3} s, {memory} MiB, {} runs{before}",
                one.runs.len()
            )
        }
        None => format!("{start} {}", one.message.as_deref().unwrap_or("failed")),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const RUN: &str = r#"{"time_wall_clock":{"value":2.5,"unit":"second"},
        "time_cpu":{"value":2.0,"unit":"second"},"time_user":{"value":1.5,"unit":"second"},
        "memory_peak_resident":{"value":1048576.0,"unit":"byte"},"exit_code":CODE}"#;

    fn export(codes: &[&str]) -> String {
        let runs: Vec<String> = codes.iter().map(|c| RUN.replace("CODE", c)).collect();
        format!(
            r#"{{"schema_version":2,"results":[{{"command":"x","measurements":[{}]}}]}}"#,
            runs.join(",")
        )
    }

    #[test]
    fn the_export_of_hyperfine_is_read() {
        let (runs, code) = runs_of_export(&export(&["0", "0"])).unwrap();
        assert_eq!(code, 0);
        assert_eq!(
            runs,
            vec![
                Run {
                    wall_s: 2.5,
                    cpu_s: 2.0,
                    peak_bytes: 1 << 20
                };
                2
            ]
        );
        assert_eq!(runs_of_export(&export(&["0", "3"])).unwrap().1, 3);
        // Ended by a signal.
        assert_eq!(runs_of_export(&export(&["null"])).unwrap().1, -1);
        assert!(runs_of_export(&export(&[])).is_err());
        let other = export(&["0"]).replace("\"byte\"", "\"kilobyte\"");
        assert!(runs_of_export(&other).is_err());
        let other = export(&["0"]).replace("_version\":2", "_version\":3");
        assert!(runs_of_export(&other).is_err());
    }

    #[test]
    fn the_median_is_the_middle() {
        assert_eq!(median(vec![]), None);
        assert_eq!(median(vec![3.0, 1.0, 2.0]), Some(2.0));
        assert_eq!(median(vec![4.0, 1.0, 2.0, 3.0]), Some(2.5));
    }

    #[test]
    fn long_commands_run_less_often() {
        let settings = load(&golden::repo_root().unwrap()).unwrap().settings;
        assert_eq!(repeats(1.0, &settings), 5);
        assert_eq!(repeats(599.0, &settings), 5);
        assert_eq!(repeats(600.0, &settings), 3);
        assert_eq!(repeats(1799.0, &settings), 3);
        assert_eq!(repeats(1800.0, &settings), 0);
    }

    fn options(inputs: &[&str], threads: u32, filter: &[&str]) -> Options {
        Options {
            inputs: inputs.iter().map(|s| (*s).to_owned()).collect(),
            threads: Some(threads),
            again: false,
            filter: filter.iter().map(|s| (*s).to_owned()).collect(),
        }
    }

    #[test]
    fn cases_are_chosen() {
        let manifest = load(&golden::repo_root().unwrap()).unwrap();
        let ids = |options: &Options| -> Vec<String> {
            cases(&manifest, options)
                .unwrap()
                .iter()
                .map(|(c, i, t)| format!("{} {i} {t}", c.id))
                .collect()
        };
        assert_eq!(
            ids(&options(&["hg00096-chr20"], 1, &["t7-trim", "t7-bam"])),
            [
                "t7-trim hg00096-chr20 1",
                "t7-bamutil hg00096-chr20 1",
                "t7-trim-only-damage hg00096-chr20 1"
            ]
        );
        // bamUtil takes no number of threads.
        assert_eq!(
            ids(&options(&["hg00096-chr20"], 4, &["t7-trim", "t7-bam"])),
            [
                "t7-trim hg00096-chr20 4",
                "t7-trim-only-damage hg00096-chr20 4"
            ]
        );
        assert!(
            ids(&options(&[], 1, &["t7-trim"])).contains(&"t7-trim hg00096-chr20 1".to_owned())
        );
        assert!(cases(&manifest, &options(&["nothing"], 1, &[])).is_err());
        assert!(cases(&manifest, &options(&[], 1, &["nothing"])).is_err());
    }

    #[test]
    fn a_reason_is_short() {
        let java = "Exception: Java heap space\n\tat a.b(C.java)\n\tat d.e(F.java)\n\n";
        assert_eq!(reason(java.as_bytes()), "Exception: Java heap space");
        assert_eq!(reason(b"1\n2\n3\n4\n"), "2 | 3 | 4");
    }

    #[test]
    fn measurements_are_kept_sorted() {
        let root = std::env::temp_dir().join(format!("xtask-measure-{}", std::process::id()));
        let one = |command: &str, threads, status| Measurement {
            command: command.into(),
            input: "i".into(),
            threads,
            tool: "x".into(),
            version: "1".into(),
            date: "2026-12-28T00:00:00Z".into(),
            prepare: vec![],
            run: vec!["x".into()],
            status,
            message: None,
            load: 1.5,
            prepare_runs: vec![],
            runs: vec![Run {
                wall_s: 0.1,
                cpu_s: 0.1,
                peak_bytes: 5,
            }],
        };
        let mut all = vec![
            one("b", 1, Status::Ok),
            one("a", 8, Status::TimeLimit),
            one("a", 1, Status::Failed),
        ];
        assert!(measurements(&root).unwrap().is_empty());
        save(&root, &mut all).unwrap();
        let read: Vec<_> = measurements(&root)
            .unwrap()
            .into_iter()
            .map(|m| (m.command, m.threads, m.status))
            .collect();
        assert_eq!(
            read,
            [
                ("a".to_owned(), 1, Status::Failed),
                ("a".to_owned(), 8, Status::TimeLimit),
                ("b".to_owned(), 1, Status::Ok)
            ]
        );
        fs::remove_dir_all(root).unwrap();
    }
}
