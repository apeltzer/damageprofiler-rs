//! Differential runs on real data: the original tool and this tool get the same
//! input and the same arguments, and their output folders are compared file by file.
//!
//! The runs are named in `tests/differential/runs.toml`. The original runs in the
//! container pinned in `reference-tools/manifest.toml`; this tool is built from
//! the working tree. Afterwards MultiQC, pinned the same way, reads both sets of
//! output folders, and what it parsed has to be the same.
//!
//! Nothing is stored as expected output here: the data is too large to commit
//! (see `data/datasets.toml`), so the original is run every time.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::Instant;

use anyhow::{Context, Result, bail, ensure};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use crate::golden::{self, Outputs, Tool};

/// Where the list of runs lives, relative to the repository.
const PLAN: &str = "tests/differential/runs.toml";
/// Where `--record` writes the validation record.
const RECORD: &str = "tests/differential/record.md";
/// The original tool these runs compare with; a key of the tool manifest.
const ORIGINAL: &str = "damageprofiler";

/// `tests/differential/runs.toml`.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Plan {
    #[serde(default)]
    derived: Vec<Derived>,
    run: Vec<Run>,
}

/// An input made from downloaded files before the runs.
#[derive(Deserialize, Serialize, Clone)]
#[serde(deny_unknown_fields)]
struct Derived {
    /// File name below `derived/`.
    name: String,
    /// What the file is.
    description: String,
    /// A tool of the manifest that writes the file.
    tool: Option<String>,
    /// Its arguments.
    #[serde(default)]
    args: Vec<String>,
    /// A gzip file to decompress.
    gunzip: Option<String>,
    /// A file to copy.
    copy: Option<String>,
    /// A FASTA file to index; the index is `<name>`.
    faidx: Option<String>,
}

/// One comparison.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Run {
    /// Name of the run and of its output folder.
    name: String,
    /// Which part of the test matrix it covers.
    covers: String,
    /// Arguments of the original tool, without `-o`.
    args: Vec<String>,
    /// Identifier of the registered deviation this run shows, if any.
    deviation: Option<String>,
    /// Folders of the output that only this tool writes, by that deviation.
    #[serde(default)]
    only_ours: Vec<String>,
}

/// How the files of two output folders relate.
#[derive(Default, Debug, PartialEq, Eq)]
struct Comparison {
    identical: Vec<String>,
    different: Vec<String>,
    only_original: Vec<String>,
    only_ours: Vec<String>,
}

impl Comparison {
    fn of(original: &Outputs, ours: &Outputs) -> Self {
        let mut result = Self::default();
        for (name, bytes) in original {
            match ours.get(name) {
                Some(other) if other == bytes => result.identical.push(name.clone()),
                Some(_) => result.different.push(name.clone()),
                None => result.only_original.push(name.clone()),
            }
        }
        for name in ours.keys() {
            if !original.contains_key(name) {
                result.only_ours.push(name.clone());
            }
        }
        result
    }

    /// Files of the original that were compared.
    fn compared(&self) -> usize {
        self.identical.len() + self.different.len() + self.only_original.len()
    }

    /// `None` when the comparison is what the run states: every file of the
    /// original is there with the same bytes, and this tool writes more only
    /// in the folders the run names. Otherwise what is wrong.
    fn verdict(&self, run: &Run) -> Option<String> {
        let mut problems = Vec::new();
        if self.compared() == 0 {
            problems.push("the original tool wrote no file to compare".to_string());
        }
        let mut list = |what: &str, names: &[String]| {
            if !names.is_empty() {
                problems.push(format!("{what}: {}", names.join(", ")));
            }
        };
        list("different", &self.different);
        list("missing in this tool's output", &self.only_original);
        let stated = |name: &String| {
            run.only_ours
                .iter()
                .any(|folder| name.starts_with(&format!("{folder}/")))
        };
        let unstated: Vec<String> = self
            .only_ours
            .iter()
            .filter(|name| !stated(name))
            .cloned()
            .collect();
        list("written by this tool only", &unstated);
        let stale: Vec<String> = run
            .only_ours
            .iter()
            .filter(|folder| {
                !self
                    .only_ours
                    .iter()
                    .any(|name| name.starts_with(&format!("{folder}/")))
            })
            .cloned()
            .collect();
        list(
            "stated as written by this tool only, but not found so",
            &stale,
        );
        (!problems.is_empty()).then(|| problems.join("; "))
    }
}

/// What a run came to.
struct Outcome {
    comparison: Comparison,
    problem: Option<String>,
    /// Reads this tool counted, from its summary on standard error.
    reads: Option<u64>,
    original_seconds: f64,
    our_seconds: f64,
}

/// The paths of an argument list that name inputs: `data/...` and `derived/...`.
fn inputs(args: &[String]) -> impl Iterator<Item = &String> {
    args.iter()
        .filter(|arg| arg.starts_with("data/") || arg.starts_with("derived/"))
}

impl Derived {
    /// The files this one is made from.
    fn sources(&self) -> Vec<&String> {
        inputs(&self.args)
            .filter(|path| **path != format!("derived/{}", self.name))
            .chain(&self.gunzip)
            .chain(&self.copy)
            .chain(&self.faidx)
            .collect()
    }
}

fn safe_name(name: &str) -> bool {
    !name.is_empty()
        && !name.starts_with('.')
        && name
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-'))
}

/// Checks the plan against itself, the tool manifest and the dataset manifest.
fn validate(
    plan: &Plan,
    tools: &BTreeMap<String, Tool>,
    data: &BTreeMap<String, Option<String>>,
    root: &Path,
) -> Result<()> {
    let mut made = BTreeSet::new();
    let known = |path: &str, made: &BTreeSet<String>| -> Result<()> {
        if let Some(file) = path.strip_prefix("data/") {
            ensure!(
                data.contains_key(file),
                "`{path}` is not a file of data/datasets.toml"
            );
        } else if let Some(name) = path.strip_prefix("derived/") {
            ensure!(
                made.contains(name),
                "`{path}` is used before a [[derived]] entry makes it"
            );
        }
        Ok(())
    };
    for derived in &plan.derived {
        let name = &derived.name;
        ensure!(
            safe_name(name),
            "derived name `{name}` is not a plain file name"
        );
        let kinds = [
            derived.tool.is_some(),
            derived.gunzip.is_some(),
            derived.copy.is_some(),
            derived.faidx.is_some(),
        ];
        ensure!(
            kinds.iter().filter(|kind| **kind).count() == 1,
            "derived `{name}` needs exactly one of tool, gunzip, copy and faidx"
        );
        if let Some(tool) = &derived.tool {
            ensure!(
                tools.contains_key(tool),
                "derived `{name}`: no tool `{tool}`"
            );
            ensure!(
                derived.args.contains(&format!("derived/{name}")),
                "derived `{name}`: its arguments do not name derived/{name}"
            );
        } else {
            ensure!(
                derived.args.is_empty(),
                "derived `{name}`: args without tool"
            );
        }
        if let Some(fasta) = &derived.faidx {
            ensure!(
                format!("{fasta}.fai") == format!("derived/{name}"),
                "derived `{name}`: the index of `{fasta}` is `{fasta}.fai`"
            );
        }
        if let Some(copy) = &derived.copy {
            ensure!(
                copy.starts_with("data/") || root.join(copy).is_file(),
                "derived `{name}`: `{copy}` is not a file of this repository"
            );
        }
        for source in derived.sources() {
            known(source, &made).with_context(|| format!("derived `{name}`"))?;
        }
        ensure!(
            made.insert(name.clone()),
            "derived `{name}` is listed twice"
        );
    }

    let mut names = BTreeSet::new();
    for run in &plan.run {
        let name = &run.name;
        ensure!(
            safe_name(name),
            "run name `{name}` is not a plain file name"
        );
        ensure!(names.insert(name), "run `{name}` is listed twice");
        ensure!(
            !run.covers.is_empty(),
            "run `{name}` does not say what it covers"
        );
        ensure!(
            !run.args.iter().any(|arg| arg == "-o" || arg == "--output"),
            "run `{name}`: the output folder is set by the harness"
        );
        ensure!(
            inputs(&run.args).next().is_some(),
            "run `{name}` names no input below data/ or derived/"
        );
        for input in inputs(&run.args) {
            known(input, &made).with_context(|| format!("run `{name}`"))?;
        }
        ensure!(
            run.deviation.is_some() != run.only_ours.is_empty(),
            "run `{name}`: `deviation` and `only_ours` go together"
        );
    }
    Ok(())
}

/// The derived inputs the given runs need, in the order of the plan.
fn needed<'a>(plan: &'a Plan, runs: &[&Run]) -> Vec<&'a Derived> {
    let mut wanted: BTreeSet<String> = runs
        .iter()
        .flat_map(|run| inputs(&run.args))
        .filter_map(|path| path.strip_prefix("derived/"))
        .map(str::to_owned)
        .collect();
    // An entry can only use entries before it, so one pass from the end finds
    // everything. An index is wanted whenever its FASTA file is.
    let mut keep = vec![false; plan.derived.len()];
    for (index, derived) in plan.derived.iter().enumerate().rev() {
        let indexed_is_wanted = derived
            .faidx
            .as_deref()
            .and_then(|fasta| fasta.strip_prefix("derived/"))
            .is_some_and(|fasta| wanted.contains(fasta));
        if wanted.contains(&derived.name) || indexed_is_wanted {
            keep[index] = true;
            for source in derived.sources() {
                if let Some(name) = source.strip_prefix("derived/") {
                    wanted.insert(name.to_owned());
                }
            }
        }
    }
    // A FASTA file that became wanted late may have its index further down.
    for (index, derived) in plan.derived.iter().enumerate() {
        let indexed_is_wanted = derived
            .faidx
            .as_deref()
            .and_then(|fasta| fasta.strip_prefix("derived/"))
            .is_some_and(|fasta| wanted.contains(fasta));
        keep[index] |= indexed_is_wanted;
    }
    plan.derived
        .iter()
        .zip(keep)
        .filter_map(|(derived, keep)| keep.then_some(derived))
        .collect()
}

/// The directories of one invocation.
struct Work {
    /// `data/cache/datasets`.
    data: PathBuf,
    /// Derived inputs; kept between invocations.
    derived: PathBuf,
    /// Output folders of the original tool, one per run.
    original: PathBuf,
    /// Working directory of this tool: `data` and `derived` as links, `out` for its folders.
    ours: PathBuf,
    /// The same for its second run of everything, with several threads.
    threaded: PathBuf,
    /// Standard output and standard error of every program that was run.
    logs: PathBuf,
    /// Output of MultiQC, one folder per side.
    multiqc: PathBuf,
}

impl Work {
    fn prepare(root: &Path) -> Result<Self> {
        let base = root.join("target/differential");
        let work = Self {
            data: root.join("data/cache/datasets"),
            derived: base.join("derived"),
            original: base.join("original"),
            ours: base.join("ours"),
            threaded: base.join("ours-threads"),
            logs: base.join("logs"),
            multiqc: base.join("multiqc"),
        };
        for stale in [
            &work.original,
            &work.ours,
            &work.threaded,
            &work.logs,
            &work.multiqc,
        ] {
            if stale.exists() {
                fs::remove_dir_all(stale)?;
            }
        }
        for directory in [&work.derived, &work.original, &work.logs] {
            fs::create_dir_all(directory)?;
        }
        for ours in [&work.ours, &work.threaded] {
            fs::create_dir_all(ours.join("out"))?;
            link(&work.data, &ours.join("data"))?;
            link(&work.derived, &ours.join("derived"))?;
        }
        Ok(work)
    }

    /// The file behind a path of the plan.
    fn host(&self, root: &Path, path: &str) -> PathBuf {
        if let Some(file) = path.strip_prefix("data/") {
            self.data.join(file)
        } else if let Some(name) = path.strip_prefix("derived/") {
            self.derived.join(name)
        } else {
            root.join(path)
        }
    }

    /// `docker run` with `data` and `derived` where the plan's paths expect them.
    fn docker(&self, tool: &Tool, derived_writable: bool) -> Command {
        let mut docker = golden::docker(tool);
        docker
            .arg("--volume")
            .arg(format!("{}:/work/data:ro", self.data.display()))
            .arg("--volume")
            .arg(format!(
                "{}:/work/derived{}",
                self.derived.display(),
                if derived_writable { "" } else { ":ro" }
            ))
            .args(["--workdir", "/work", "--env", "HOME=/tmp"])
            .stdin(Stdio::null());
        docker
    }
}

#[cfg(unix)]
pub(crate) fn link(target: &Path, link: &Path) -> Result<()> {
    std::os::unix::fs::symlink(target, link)
        .with_context(|| format!("linking {} to {}", link.display(), target.display()))
}

#[cfg(not(unix))]
pub(crate) fn link(_target: &Path, _link: &Path) -> Result<()> {
    bail!("the differential runs need a system with symbolic links and Docker")
}

/// Runs a prepared Docker command; its streams go to `logs/<label>.stdout` and `.stderr`.
fn run_logged(mut command: Command, logs: &Path, label: &str) -> Result<Option<i32>> {
    let output = command
        .output()
        .with_context(|| format!("starting {:?}", command.get_program()))?;
    fs::write(logs.join(format!("{label}.stdout")), &output.stdout)?;
    fs::write(logs.join(format!("{label}.stderr")), &output.stderr)?;
    if command.get_program() == "docker" && matches!(output.status.code(), Some(125..=127)) {
        bail!(
            "docker could not run the container: {}",
            String::from_utf8_lossy(&output.stderr)
        );
    }
    Ok(output.status.code())
}

fn sha256(path: &Path) -> Result<String> {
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

/// Makes one derived input, unless it is there from the same recipe.
fn derive(
    derived: &Derived,
    tools: &BTreeMap<String, Tool>,
    work: &Work,
    root: &Path,
) -> Result<()> {
    let target = work.derived.join(&derived.name);
    let stamp_file = work.derived.join(format!(".{}.recipe", derived.name));
    // The recipe, the pinned tool and the sources decide the content.
    let tool = derived
        .tool
        .as_deref()
        .or(derived.faidx.as_ref().map(|_| "samtools"))
        .map(|key| {
            tools
                .get(key)
                .with_context(|| format!("no tool `{key}` in the manifest"))
        })
        .transpose()?;
    let mut sources = BTreeMap::new();
    for source in derived.sources() {
        let path = work.host(root, source);
        let size = fs::metadata(&path)
            .with_context(|| format!("derived `{}`: reading {source}", derived.name))?
            .len();
        sources.insert(source.clone(), size);
    }
    let stamp = serde_json::to_string(&(derived, tool.map(|tool| &tool.digest), &sources))?;
    if target.is_file() && fs::read_to_string(&stamp_file).is_ok_and(|old| old == stamp) {
        return Ok(());
    }
    println!("making   derived/{}", derived.name);
    let _ = fs::remove_file(&stamp_file);

    if let Some(source) = &derived.copy {
        fs::copy(work.host(root, source), &target)?;
    } else if let Some(source) = &derived.gunzip {
        let compressed = fs::File::open(work.host(root, source))?;
        let mut decoder = flate2::read::MultiGzDecoder::new(std::io::BufReader::new(compressed));
        let mut out = std::io::BufWriter::new(fs::File::create(&target)?);
        std::io::copy(&mut decoder, &mut out).with_context(|| format!("decompressing {source}"))?;
    } else {
        let tool = tool.expect("a tool or an index, checked by validate");
        let args: Vec<String> = match &derived.faidx {
            Some(fasta) => vec!["faidx".into(), fasta.clone()],
            None => derived.args.clone(),
        };
        let mut docker = work.docker(tool, true);
        docker
            .arg(golden::image(tool))
            .args(&tool.command)
            .args(&args);
        let label = format!("derived.{}", derived.name);
        let code = run_logged(docker, &work.logs, &label)?;
        ensure!(
            code == Some(0),
            "making derived/{} failed with exit code {code:?}; see {}",
            derived.name,
            work.logs.join(format!("{label}.stderr")).display()
        );
    }
    ensure!(
        target.is_file(),
        "the recipe of derived/{} did not write that file",
        derived.name
    );
    fs::write(stamp_file, stamp)?;
    Ok(())
}

/// The reads this tool says it counted: the sum over the lines of its summary.
fn reads_counted(stderr: &str) -> Option<u64> {
    let counts: Vec<u64> = stderr
        .lines()
        .filter(|line| line.contains(" reads") && line.contains(" counted"))
        .filter_map(|line| line.split_whitespace().next()?.parse().ok())
        .collect();
    (!counts.is_empty()).then(|| counts.iter().sum())
}

/// The folder a run writes to, as both tools are told.
/// Threads of the second run of this tool. With eight, two unpack the input
/// and six count.
const THREADS: usize = 8;

/// The names that two sets of files do not have in common with equal content.
fn unequal(a: &BTreeMap<String, Vec<u8>>, b: &BTreeMap<String, Vec<u8>>) -> Vec<String> {
    let names: BTreeSet<&String> = a.keys().chain(b.keys()).collect();
    names
        .into_iter()
        .filter(|name| a.get(*name) != b.get(*name))
        .cloned()
        .collect()
}

fn output_folder(run: &Run) -> String {
    format!("out/{}", run.name)
}

fn execute(run: &Run, original: &Tool, binary: &Path, work: &Work) -> Result<Outcome> {
    let folder = output_folder(run);

    let mut docker = work.docker(original, false);
    docker
        .arg("--volume")
        .arg(format!("{}:/work/out", work.original.display()))
        .arg(golden::image(original))
        .args(&original.command)
        .args(&run.args)
        .args(["-o", &folder]);
    let started = Instant::now();
    let original_code = run_logged(docker, &work.logs, &format!("{}.original", run.name))?;
    let original_seconds = started.elapsed().as_secs_f64();

    let mut ours = Command::new(binary);
    ours.current_dir(&work.ours)
        .arg("legacy")
        .args(&run.args)
        .args(["-o", &folder])
        .stdin(Stdio::null());
    let started = Instant::now();
    let our_code = run_logged(ours, &work.logs, &format!("{}.ours", run.name))?;
    let our_seconds = started.elapsed().as_secs_f64();
    let stderr =
        fs::read_to_string(work.logs.join(format!("{}.ours.stderr", run.name))).unwrap_or_default();

    // Once more with several threads: the files and the messages must not change.
    let mut threaded = Command::new(binary);
    threaded
        .current_dir(&work.threaded)
        .arg("legacy")
        .args(&run.args)
        .args(["-o", &folder, "--threads", &THREADS.to_string()])
        .stdin(Stdio::null());
    let threaded_code = run_logged(threaded, &work.logs, &format!("{}.ours-threads", run.name))?;
    let threaded_stderr =
        fs::read_to_string(work.logs.join(format!("{}.ours-threads.stderr", run.name)))
            .unwrap_or_default();

    // The plots of both tools are drawn differently: they are compared by
    // name only, and left out of the comparison of the files with the log.
    // The summary of several species, `<input>_summary.pdf`, comes with M3-06.
    let ignored = |name: &str| original.ignore.iter().any(|suffix| name.ends_with(suffix));
    let plots = |files: &BTreeMap<String, Vec<u8>>| -> Vec<String> {
        files
            .keys()
            .filter(|name| name.ends_with(".svg") || name.ends_with(".pdf"))
            .filter(|name| !name.ends_with("_summary.pdf"))
            .cloned()
            .collect()
    };
    let mut original_files = golden::read_tree(&work.original.join(&run.name))?;
    let all_ours = golden::read_tree(&work.ours.join(&folder))?;
    // A folder that only this tool writes, as the run states (D-11), has
    // plots that the original tool does not have either.
    let (original_plots, mut our_plots) = (plots(&original_files), plots(&all_ours));
    our_plots.retain(|name| {
        !run.only_ours
            .iter()
            .any(|folder| name.starts_with(&format!("{folder}/")))
    });
    original_files.retain(|name, _| !ignored(name));
    let mut our_files = all_ours.clone();
    our_files.retain(|name, _| !ignored(name));
    let comparison = Comparison::of(&original_files, &our_files);

    let mut problems = Vec::new();
    if original_code != Some(0) {
        problems.push(format!("the original tool ended with {original_code:?}"));
    }
    if our_code != Some(0) {
        problems.push(format!("this tool ended with {our_code:?}"));
    }
    problems.extend(comparison.verdict(run));
    if original_code == Some(0) && our_code == Some(0) && original_plots != our_plots {
        problems.push(format!(
            "the plot files have other names: {original_plots:?} and {our_plots:?}"
        ));
    }
    let threaded_files = golden::read_tree(&work.threaded.join(&folder))?;
    if threaded_code != our_code {
        problems.push(format!(
            "with {THREADS} threads this tool ended with {threaded_code:?}"
        ));
    }
    if threaded_files != all_ours {
        problems.push(format!(
            "with {THREADS} threads this tool wrote other files: {}",
            unequal(&all_ours, &threaded_files).join(", ")
        ));
    }
    if threaded_stderr != stderr {
        problems.push(format!(
            "with {THREADS} threads this tool said something else on standard error"
        ));
    }
    Ok(Outcome {
        comparison,
        problem: (!problems.is_empty()).then(|| problems.join("; ")),
        reads: reads_counted(&stderr),
        original_seconds,
        our_seconds,
    })
}

/// What MultiQC made of both sides.
struct Downstream {
    /// Output folders it was given, per side.
    folders: usize,
    /// Samples its DamageProfiler module reported, per side.
    samples: usize,
    /// Top-level entries of `multiqc_data.json` that were compared.
    entries: usize,
    problem: Option<String>,
}

/// Entries of `multiqc_data.json` that hold the time of the run, not data.
const VOLATILE: [&str; 1] = ["report_creation_date"];

/// The top-level entries in which two `multiqc_data.json` documents differ.
fn differing_entries(a: &serde_json::Value, b: &serde_json::Value) -> Result<(usize, Vec<String>)> {
    let (Some(a), Some(b)) = (a.as_object(), b.as_object()) else {
        bail!("multiqc_data.json is not an object");
    };
    let keys: BTreeSet<&String> = a
        .keys()
        .chain(b.keys())
        .filter(|key| !VOLATILE.contains(&key.as_str()))
        .collect();
    let differing = keys
        .iter()
        .filter(|key| a.get(key.as_str()) != b.get(key.as_str()))
        .map(|key| (*key).clone())
        .collect();
    Ok((keys.len(), differing))
}

/// The samples of MultiQC's DamageProfiler module.
fn samples(data: &serde_json::Value) -> usize {
    data.pointer("/report_saved_raw_data/multiqc_damageprofiler_metrics")
        .and_then(serde_json::Value::as_object)
        .map_or(0, serde_json::Map::len)
}

fn multiqc(runs: &[&Run], tool: &Tool, work: &Work) -> Result<Downstream> {
    let folders: Vec<String> = runs.iter().map(|run| output_folder(run)).collect();
    let mut parsed = Vec::new();
    for (side, tree) in [
        ("original", &work.original),
        ("ours", &work.ours.join("out")),
    ] {
        let target = work.multiqc.join(side);
        fs::create_dir_all(&target)?;
        let mut docker = golden::docker(tool);
        docker
            .arg("--volume")
            .arg(format!("{}:/work/out:ro", tree.display()))
            .arg("--volume")
            .arg(format!("{}:/work/multiqc", target.display()))
            .args(["--workdir", "/work", "--env", "HOME=/tmp"])
            .stdin(Stdio::null())
            .arg(golden::image(tool))
            .args(&tool.command)
            .args(["--dirs", "--force", "--no-version-check", "-o", "multiqc"])
            .args(&folders);
        let label = format!("multiqc.{side}");
        let code = run_logged(docker, &work.logs, &label)?;
        ensure!(
            code == Some(0),
            "MultiQC failed on the {side} output with exit code {code:?}; see {}",
            work.logs.join(format!("{label}.stderr")).display()
        );
        let json = target.join("multiqc_data/multiqc_data.json");
        let data: serde_json::Value = serde_json::from_slice(
            &fs::read(&json).with_context(|| format!("reading {}", json.display()))?,
        )?;
        parsed.push(data);
    }

    let expected: usize = runs
        .iter()
        .map(|run| {
            golden::read_tree(&work.original.join(&run.name)).map(|files| {
                files
                    .keys()
                    .filter(|name| name.ends_with("dmgprof.json"))
                    .count()
            })
        })
        .sum::<Result<usize>>()?;
    let (entries, differing) = differing_entries(&parsed[0], &parsed[1])?;
    let found = (samples(&parsed[0]), samples(&parsed[1]));
    let mut problems = Vec::new();
    if found != (expected, expected) {
        problems.push(format!(
            "{expected} dmgprof.json files, but MultiQC reports {} samples for the original and {} for this tool",
            found.0, found.1
        ));
    }
    if !differing.is_empty() {
        problems.push(format!(
            "multiqc_data.json differs in {}",
            differing.join(", ")
        ));
    }
    Ok(Downstream {
        folders: folders.len(),
        samples: found.0,
        entries,
        problem: (!problems.is_empty()).then(|| problems.join("; ")),
    })
}

/// A number with commas between groups of three digits.
fn grouped(number: u64) -> String {
    let digits = number.to_string();
    let mut text = String::new();
    for (index, digit) in digits.chars().enumerate() {
        if index > 0 && (digits.len() - index).is_multiple_of(3) {
            text.push(',');
        }
        text.push(digit);
    }
    text
}

fn pinned(name: &str, tool: &Tool) -> String {
    format!(
        "| {name} | {} | `{}@{}` ({}) | {} |\n",
        tool.version,
        tool.image,
        tool.digest,
        tool.tag,
        tool.runtime.as_deref().unwrap_or("")
    )
}

/// The validation record: what was compared with what, and what came of it.
#[allow(clippy::too_many_arguments, reason = "one writer for one document")]
fn record(
    plan: &Plan,
    runs: &[(&Run, Outcome)],
    downstream: &Downstream,
    tools: &BTreeMap<String, Tool>,
    data: &BTreeMap<String, Option<String>>,
    work: &Work,
    root: &Path,
    version: &str,
) -> Result<String> {
    use std::fmt::Write as _;
    let date = golden::utc_now()?;
    let date = date.split('T').next().unwrap_or(&date);
    let files: usize = runs.iter().map(|(_, o)| o.comparison.compared()).sum();
    let identical: usize = runs.iter().map(|(_, o)| o.comparison.identical.len()).sum();
    let reads: u64 = runs.iter().filter_map(|(_, o)| o.reads).sum();

    let mut text = String::new();
    writeln!(
        text,
        "# Differential runs against DamageProfiler 1.1 on real data\n"
    )?;
    writeln!(
        text,
        "Written by `cargo xtask differential --record` on {date}. Do not edit by hand: change [runs.toml](runs.toml) and run the command again.\n"
    )?;
    writeln!(
        text,
        "Each run gives DamageProfiler 1.1 and `damageprofiler-rs legacy` the same input and the same arguments, in directories where the input has the same path, and compares every file DamageProfiler writes except its log and its plots, byte for byte. The datasets are those of [data/datasets.toml](../../data/datasets.toml).\n"
    )?;
    writeln!(text, "## Result\n")?;
    writeln!(
        text,
        "- {} runs, {files} files of DamageProfiler 1.1 compared, **{identical} identical**. The runs counted {} reads together; a file that several runs use counts in each.",
        runs.len(),
        grouped(reads)
    )?;
    for (run, outcome) in runs {
        if let Some(deviation) = &run.deviation {
            writeln!(
                text,
                "- `{}` shows the registered deviation {deviation} ([docs/deviations.md](../../docs/deviations.md)): this tool also writes {} files in {}, which DamageProfiler 1.1 does not write. The files both write are identical.",
                run.name,
                outcome.comparison.only_ours.len(),
                run.only_ours
                    .iter()
                    .map(|folder| format!("`{folder}/`"))
                    .collect::<Vec<_>>()
                    .join(", ")
            )?;
        }
    }
    writeln!(
        text,
        "- Every run was repeated with `--threads {THREADS}`: this tool wrote the same files and the same messages as with one thread."
    )?;
    writeln!(
        text,
        "- MultiQC read the {} output folders without a registered deviation from both tools and reported {} samples for each. The {} entries of `multiqc_data.json` other than the time of the run are equal: general statistics, the data of every plot, the saved raw data and the list of sources.\n",
        downstream.folders, downstream.samples, downstream.entries
    )?;

    writeln!(text, "## Tools\n")?;
    writeln!(
        text,
        "| Tool | Version | Container | Runtime |\n| --- | --- | --- | --- |"
    )?;
    writeln!(
        text,
        "| damageprofiler-rs | {version} | none: built from this repository with `cargo build --release` | |"
    )?;
    text.push_str(&pinned("DamageProfiler", &tools[ORIGINAL]));
    text.push_str(&pinned(
        "samtools, for the derived inputs",
        &tools["samtools"],
    ));
    text.push_str(&pinned("MultiQC", &tools["multiqc"]));

    writeln!(text, "\n## Runs\n")?;
    writeln!(
        text,
        "The command of DamageProfiler 1.1 is `damageprofiler` followed by the arguments below and `-o out/<run>`; the command of this tool is `damageprofiler-rs legacy` followed by the same.\n"
    )?;
    writeln!(
        text,
        "| Run | What it covers | Arguments | Reads counted | Files compared | Identical |\n| --- | --- | --- | ---: | ---: | ---: |"
    )?;
    for (run, outcome) in runs {
        writeln!(
            text,
            "| `{}` | {} | `{}` | {} | {} | {} |",
            run.name,
            run.covers,
            run.args.join(" ").replace('|', "\\|"),
            outcome.reads.map_or("?".to_string(), grouped),
            outcome.comparison.compared(),
            outcome.comparison.identical.len()
        )?;
    }

    writeln!(text, "\n## Inputs\n")?;
    writeln!(text, "| File | SHA-256 | Made by |\n| --- | --- | --- |")?;
    let used: BTreeSet<&String> = runs.iter().flat_map(|(run, _)| inputs(&run.args)).collect();
    let chosen: Vec<&Run> = runs.iter().map(|(run, _)| *run).collect();
    let made: Vec<&Derived> = needed(plan, &chosen);
    let sources: BTreeSet<&String> = made
        .iter()
        .flat_map(|derived| derived.sources())
        .chain(used.iter().copied())
        .filter(|path| path.starts_with("data/"))
        .collect();
    for path in sources {
        let sum = sha256(&work.host(root, path))?;
        if let Some(Some(stated)) = data.get(path.trim_start_matches("data/")) {
            ensure!(
                *stated == sum,
                "{path} does not have the checksum of data/datasets.toml"
            );
        }
        writeln!(text, "| `{path}` | `{sum}` | downloaded |")?;
    }
    for derived in made {
        let recipe = if let Some(tool) = &derived.tool {
            format!("`{tool} {}`", derived.args.join(" ").replace('|', "\\|"))
        } else if let Some(source) = &derived.gunzip {
            format!("decompressing `{source}`")
        } else if let Some(source) = &derived.copy {
            format!("copying `{source}`")
        } else {
            format!(
                "`samtools faidx {}`",
                derived.faidx.as_deref().unwrap_or_default()
            )
        };
        writeln!(
            text,
            "| `derived/{}` | `{}` | {recipe} |",
            derived.name,
            sha256(&work.derived.join(&derived.name))?
        )?;
    }
    Ok(text)
}

/// Runs the comparisons whose name contains `filter`. With `write_record`, all
/// of them, and the validation record is replaced when they pass.
/// The name and the arguments of every run of the plan, for other tasks that
/// run this tool on the same data.
pub(crate) fn runs(root: &Path) -> Result<Vec<(String, Vec<String>)>> {
    let plan: Plan = toml::from_str(
        &fs::read_to_string(root.join(PLAN)).with_context(|| format!("reading {PLAN}"))?,
    )
    .with_context(|| format!("parsing {PLAN}"))?;
    Ok(plan
        .run
        .into_iter()
        .map(|run| (run.name, run.args))
        .collect())
}

pub fn run(filter: Option<&str>, write_record: bool) -> Result<()> {
    ensure!(
        !(write_record && filter.is_some()),
        "the record covers every run; leave out the filter"
    );
    let root = golden::repo_root()?;
    let tools = golden::manifest(&root)?.tools;
    let data = crate::data::files()?;
    let plan: Plan = toml::from_str(
        &fs::read_to_string(root.join(PLAN)).with_context(|| format!("reading {PLAN}"))?,
    )
    .with_context(|| format!("parsing {PLAN}"))?;
    validate(&plan, &tools, &data, &root).with_context(|| format!("in {PLAN}"))?;
    let original = tools
        .get(ORIGINAL)
        .with_context(|| format!("no tool `{ORIGINAL}` in the manifest"))?;
    let multiqc_tool = tools
        .get("multiqc")
        .context("no tool `multiqc` in the manifest")?;

    let runs: Vec<&Run> = plan
        .run
        .iter()
        .filter(|run| filter.is_none_or(|text| run.name.contains(text)))
        .collect();
    ensure!(!runs.is_empty(), "no run matched");

    let work = Work::prepare(&root)?;
    let derived = needed(&plan, &runs);
    let missing: BTreeSet<&str> = runs
        .iter()
        .flat_map(|run| inputs(&run.args))
        .chain(derived.iter().flat_map(|derived| derived.sources()))
        .filter(|path| path.starts_with("data/") && !work.host(&root, path).is_file())
        .filter_map(|path| path.split('/').nth(1))
        .collect();
    ensure!(
        missing.is_empty(),
        "datasets are not downloaded yet; run `cargo xtask data fetch {}`",
        missing.into_iter().collect::<Vec<_>>().join(" ")
    );

    let status = Command::new(env!("CARGO"))
        .current_dir(&root)
        .args(["build", "--release", "--package", "damageprofiler-rs"])
        .status()
        .context("building damageprofiler-rs")?;
    ensure!(status.success(), "building damageprofiler-rs failed");
    let binary = root
        .join("target/release")
        .join(format!("damageprofiler-rs{}", std::env::consts::EXE_SUFFIX));
    let version = Command::new(&binary).arg("--version").output()?;
    let version = String::from_utf8_lossy(&version.stdout)
        .trim()
        .trim_start_matches("damageprofiler-rs ")
        .to_string();

    // Before any container starts, so that Docker's messages about fetching an
    // image are not in the logs of a run.
    for tool in [original, multiqc_tool]
        .into_iter()
        .chain(derived.iter().filter_map(|derived| {
            let key = derived
                .tool
                .as_deref()
                .or(derived.faidx.as_ref().map(|_| "samtools"))?;
            tools.get(key)
        }))
    {
        golden::ensure_image(tool)?;
    }
    for derived in &derived {
        derive(derived, &tools, &work, &root)?;
    }

    let mut outcomes = Vec::new();
    for run in &runs {
        let outcome =
            execute(run, original, &binary, &work).with_context(|| format!("run {}", run.name))?;
        let verdict = match (&outcome.problem, &run.deviation) {
            (Some(_), _) => "FAILED".to_string(),
            (None, Some(deviation)) => deviation.clone(),
            (None, None) => "identical".to_string(),
        };
        println!(
            "{verdict:<9} {:<26} {:>3} files {:>9} reads   original {:>6.1} s   this tool {:>6.2} s",
            run.name,
            outcome.comparison.compared(),
            outcome.reads.map_or("?".to_string(), |n| n.to_string()),
            outcome.original_seconds,
            outcome.our_seconds
        );
        if let Some(problem) = &outcome.problem {
            println!("          {problem}");
        }
        outcomes.push((*run, outcome));
    }

    let plain: Vec<&Run> = runs
        .iter()
        .copied()
        .filter(|run| run.deviation.is_none())
        .collect();
    let downstream = if plain.is_empty() {
        // MultiQC has nothing to read that both tools are expected to write alike.
        Downstream {
            folders: 0,
            samples: 0,
            entries: 0,
            problem: None,
        }
    } else {
        multiqc(&plain, multiqc_tool, &work)?
    };
    match &downstream.problem {
        None if plain.is_empty() => {
            println!("skipped   MultiQC: every chosen run has a registered deviation");
        }
        None => println!(
            "identical MultiQC: {} samples from {} folders, {} entries of multiqc_data.json",
            downstream.samples, downstream.folders, downstream.entries
        ),
        Some(problem) => println!("FAILED    MultiQC: {problem}"),
    }

    let failed: Vec<&str> = outcomes
        .iter()
        .filter(|(_, outcome)| outcome.problem.is_some())
        .map(|(run, _)| run.name.as_str())
        .chain(downstream.problem.as_ref().map(|_| "MultiQC"))
        .collect();
    println!(
        "\noutput folders and logs are in {}",
        root.join("target/differential").display()
    );
    ensure!(failed.is_empty(), "not as stated: {}", failed.join(", "));

    if write_record {
        let text = record(
            &plan,
            &outcomes,
            &downstream,
            &tools,
            &data,
            &work,
            &root,
            &version,
        )?;
        fs::write(root.join(RECORD), text)?;
        println!("wrote {RECORD}");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tree(files: &[(&str, &str)]) -> Outputs {
        files
            .iter()
            .map(|(name, content)| ((*name).to_string(), content.as_bytes().to_vec()))
            .collect()
    }

    fn a_run(only_ours: &[&str]) -> Run {
        Run {
            name: "r".into(),
            covers: "c".into(),
            args: vec!["-i".into(), "data/a/b.bam".into()],
            deviation: (!only_ours.is_empty()).then(|| "D-11".to_string()),
            only_ours: only_ours.iter().map(|s| (*s).to_string()).collect(),
        }
    }

    #[test]
    fn the_committed_plan_is_valid() {
        let root = golden::repo_root().unwrap();
        let tools = golden::manifest(&root).unwrap().tools;
        let data = crate::data::files().unwrap();
        let plan: Plan = toml::from_str(&fs::read_to_string(root.join(PLAN)).unwrap()).unwrap();
        validate(&plan, &tools, &data, &root).unwrap();
        assert!(tools.contains_key("multiqc") && tools.contains_key("samtools"));
        // Every derived input is used by a run.
        let all: Vec<&Run> = plan.run.iter().collect();
        assert_eq!(needed(&plan, &all).len(), plan.derived.len());
    }

    #[test]
    fn a_plan_with_a_mistake_is_refused() {
        let root = golden::repo_root().unwrap();
        let tools = golden::manifest(&root).unwrap().tools;
        let data: BTreeMap<String, Option<String>> = [("a/b.bam".to_string(), None)].into();
        let check = |text: &str| {
            let plan: Plan = toml::from_str(text).unwrap();
            validate(&plan, &tools, &data, &root).map_err(|err| format!("{err:#}"))
        };
        let run = "[[run]]\nname = \"r\"\ncovers = \"c\"\n";
        assert_eq!(
            check(&format!("{run}args = [\"-i\", \"data/a/b.bam\"]")),
            Ok(())
        );
        for (text, message) in [
            (
                format!("{run}args = [\"-i\", \"data/a/c.bam\"]"),
                "not a file of data/datasets.toml",
            ),
            (
                format!("{run}args = [\"-i\", \"derived/x.bam\"]"),
                "before a [[derived]] entry",
            ),
            (format!("{run}args = [\"-i\", \"b.bam\"]"), "names no input"),
            (
                format!("{run}args = [\"-i\", \"data/a/b.bam\", \"-o\", \"x\"]"),
                "set by the harness",
            ),
            (
                format!("{run}args = [\"-i\", \"data/a/b.bam\"]\nonly_ours = [\"x\"]"),
                "go together",
            ),
            (
                format!(
                    "{run}args = [\"-i\", \"data/a/b.bam\"]\n{run}args = [\"-i\", \"data/a/b.bam\"]"
                ),
                "listed twice",
            ),
            (
                format!(
                    "{run}args = [\"-i\", \"data/a/b.bam\"]\n[[derived]]\nname = \"x\"\ndescription = \"d\""
                ),
                "exactly one of",
            ),
            (
                format!(
                    "{run}args = [\"-i\", \"data/a/b.bam\"]\n[[derived]]\nname = \"x\"\ndescription = \"d\"\ntool = \"samtools\"\nargs = [\"view\"]"
                ),
                "do not name derived/x",
            ),
            (
                format!(
                    "{run}args = [\"-i\", \"data/a/b.bam\"]\n[[derived]]\nname = \"x.fai\"\ndescription = \"d\"\nfaidx = \"derived/y\""
                ),
                "the index of",
            ),
            (
                format!(
                    "{run}args = [\"-i\", \"data/a/b.bam\"]\n[[derived]]\nname = \"../x\"\ndescription = \"d\"\ncopy = \"data/a/b.bam\""
                ),
                "not a plain file name",
            ),
        ] {
            let error = check(&text).expect_err(&text);
            assert!(error.contains(message), "{text}: {error}");
        }
    }

    #[test]
    fn only_the_derived_inputs_of_the_chosen_runs_are_made() {
        let plan: Plan = toml::from_str(
            r#"
            [[derived]]
            name = "ref.fa"
            description = "d"
            gunzip = "data/r/ref.fa.gz"
            [[derived]]
            name = "ref.fa.fai"
            description = "d"
            faidx = "derived/ref.fa"
            [[derived]]
            name = "a.bam"
            description = "d"
            tool = "samtools"
            args = ["view", "-o", "derived/a.bam", "data/a/b.bam"]
            [[derived]]
            name = "a.sorted.bam"
            description = "d"
            tool = "samtools"
            args = ["sort", "-o", "derived/a.sorted.bam", "derived/a.bam"]
            [[run]]
            name = "plain"
            covers = "c"
            args = ["-i", "data/a/b.bam"]
            [[run]]
            name = "reference"
            covers = "c"
            args = ["-i", "data/a/b.bam", "-r", "derived/ref.fa"]
            [[run]]
            name = "sorted"
            covers = "c"
            args = ["-i", "derived/a.sorted.bam"]
            "#,
        )
        .unwrap();
        let names = |chosen: &[&str]| -> Vec<&str> {
            let runs: Vec<&Run> = plan
                .run
                .iter()
                .filter(|run| chosen.contains(&run.name.as_str()))
                .collect();
            needed(&plan, &runs)
                .iter()
                .map(|derived| derived.name.as_str())
                .collect()
        };
        assert!(names(&["plain"]).is_empty());
        // The index comes with its FASTA file although no argument names it.
        assert_eq!(names(&["reference"]), ["ref.fa", "ref.fa.fai"]);
        // What a derived input is made from is made first.
        assert_eq!(names(&["sorted"]), ["a.bam", "a.sorted.bam"]);
        assert_eq!(names(&["plain", "reference", "sorted"]).len(), 4);
    }

    #[test]
    fn folders_are_compared_file_by_file() {
        let original = tree(&[("a.txt", "1"), ("b.txt", "2"), ("s/c.txt", "3")]);
        let same = Comparison::of(&original, &original);
        assert_eq!(same.identical, ["a.txt", "b.txt", "s/c.txt"]);
        assert_eq!(same.compared(), 3);
        assert_eq!(same.verdict(&a_run(&[])), None);

        let ours = tree(&[("a.txt", "1"), ("b.txt", "two"), ("d.txt", "4")]);
        let comparison = Comparison::of(&original, &ours);
        assert_eq!(comparison.identical, ["a.txt"]);
        assert_eq!(comparison.different, ["b.txt"]);
        assert_eq!(comparison.only_original, ["s/c.txt"]);
        assert_eq!(comparison.only_ours, ["d.txt"]);
        let verdict = comparison.verdict(&a_run(&[])).unwrap();
        assert!(verdict.contains("different: b.txt"), "{verdict}");
        assert!(
            verdict.contains("missing in this tool's output: s/c.txt"),
            "{verdict}"
        );
        assert!(
            verdict.contains("written by this tool only: d.txt"),
            "{verdict}"
        );

        // Nothing to compare is not agreement.
        let nothing = Comparison::of(&Outputs::new(), &Outputs::new());
        assert!(
            nothing
                .verdict(&a_run(&[]))
                .unwrap()
                .contains("no file to compare")
        );
    }

    #[test]
    fn a_stated_deviation_has_to_be_the_one_found() {
        let original = tree(&[("x/a.txt", "1")]);
        let ours = tree(&[("x/a.txt", "1"), ("y/a.txt", "0"), ("y/b.txt", "0")]);
        let comparison = Comparison::of(&original, &ours);
        assert_eq!(comparison.verdict(&a_run(&["y"])), None);
        // Not stated, stated for another folder, and a folder whose name only starts alike.
        assert!(comparison.verdict(&a_run(&[])).is_some());
        let other = comparison.verdict(&a_run(&["z"])).unwrap();
        assert!(
            other.contains("written by this tool only: y/a.txt, y/b.txt"),
            "{other}"
        );
        assert!(other.contains("not found so: z"), "{other}");
        let longer = tree(&[("x/a.txt", "1"), ("yy/a.txt", "0")]);
        assert!(
            Comparison::of(&original, &longer)
                .verdict(&a_run(&["y"]))
                .is_some()
        );
        // A deviation that is stated but no longer there is reported too.
        let stale = Comparison::of(&original, &original)
            .verdict(&a_run(&["y"]))
            .unwrap();
        assert!(stale.contains("not found so: y"), "{stale}");
        // A difference in a file both write is never covered by it.
        let changed = tree(&[("x/a.txt", "2"), ("y/a.txt", "0")]);
        assert!(
            Comparison::of(&original, &changed)
                .verdict(&a_run(&["y"]))
                .is_some()
        );
    }

    #[test]
    fn the_summary_of_this_tool_gives_the_reads() {
        assert_eq!(
            reads_counted("mode line\n125285 reads counted, files written to out/x\n"),
            Some(125_285)
        );
        assert_eq!(
            reads_counted(
                "1479 reads on 21 counted, files\n0 reads on GL counted, files\n  warning: no reads to count.\n"
            ),
            Some(1479)
        );
        assert_eq!(reads_counted("error: no such file\n"), None);
    }

    #[test]
    fn files_that_another_run_wrote_differently_are_named() {
        let files = |list: &[(&str, &str)]| -> BTreeMap<String, Vec<u8>> {
            list.iter()
                .map(|(name, content)| ((*name).to_owned(), content.as_bytes().to_vec()))
                .collect()
        };
        let one = files(&[("a.txt", "1"), ("b.txt", "2"), ("c.txt", "3")]);
        assert!(unequal(&one, &one).is_empty());
        let other = files(&[("a.txt", "1"), ("b.txt", "two"), ("d.txt", "4")]);
        assert_eq!(unequal(&one, &other), ["b.txt", "c.txt", "d.txt"]);
    }

    #[test]
    fn numbers_are_grouped_by_thousands() {
        for (number, text) in [
            (0, "0"),
            (999, "999"),
            (1000, "1,000"),
            (12_339, "12,339"),
            (204_658, "204,658"),
            (9_710_267, "9,710,267"),
        ] {
            assert_eq!(grouped(number), text);
        }
    }

    #[test]
    fn multiqc_data_is_compared_without_the_time_of_the_run() {
        let a = serde_json::json!({
            "report_creation_date": "2026-12-19, 10:00 UTC",
            "report_general_stats_data": {"s": {"mean": 48.5}},
            "report_saved_raw_data": {"multiqc_damageprofiler_metrics": {"s": {}, "t": {}}},
        });
        let mut b = a.clone();
        b["report_creation_date"] = "2026-12-19, 10:01 UTC".into();
        assert_eq!(differing_entries(&a, &b).unwrap(), (2, vec![]));
        assert_eq!(samples(&a), 2);

        b["report_general_stats_data"]["s"]["mean"] = 48.500_000_000_000_01.into();
        assert_eq!(
            differing_entries(&a, &b).unwrap(),
            (2, vec!["report_general_stats_data".to_string()])
        );
        // An entry that only one side has is a difference.
        b["report_plot_data"] = serde_json::json!({});
        assert_eq!(differing_entries(&a, &b).unwrap().1.len(), 2);
        assert_eq!(samples(&serde_json::json!({})), 0);
        assert!(differing_entries(&serde_json::json!([]), &a).is_err());
    }
}
