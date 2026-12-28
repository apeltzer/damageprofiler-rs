//! Differential runs on real data: the original tool and this tool get the same
//! input, and their output folders are compared file by file.
//!
//! The original is DamageProfiler 1.1, which gets the same arguments as
//! `damageprofiler-rs legacy`, or mapDamage 2.2.3, whose tables `profile`
//! writes with `--emit mapdamage-2.2.3`. mapDamage is told to write into the
//! folder of the output where `profile` puts them, so that the paths are the
//! same; its tables are compared without their first line, which names the
//! program, and the rows of `lgdistribution.txt` in the order of strand and
//! length, as mapDamage writes them in the order it first saw them.
//!
//! Or the original is PMDtools 0.60, which reads SAM on standard input and
//! writes one table to standard output, from one of the files that `profile`
//! writes with `--emit pmdtools-0.60`. Its table is put where `profile` puts
//! that file. A run can state deviations of PMDtools by which the file
//! differs; how many rows differ, and by how much at most, goes into the
//! record.
//!
//! A run that `writes` reads or scores compares those instead: `score` with
//! PMDtools and pmdshodh, and `trim` with `trimBam` of bamUtil. Reads are
//! compared as SAM lines without the header, with their optional fields in
//! order; scores by read, flags, the score to three decimals and the number
//! of bases it comes from.
//!
//! The runs are named in `tests/differential/runs.toml`. The original runs in the
//! container pinned in `reference-tools/manifest.toml`; this tool is built from
//! the working tree. Afterwards MultiQC, pinned the same way, reads both sets of
//! output folders, and what it parsed has to be the same. gargammel, pinned
//! too, reads the `misincorporation.txt` of mapDamage and of this tool in every
//! run against mapDamage, and what it writes from them has to be the same.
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
/// The original tool a run compares with unless it names another; a key of
/// the tool manifest.
const ORIGINAL: &str = "damageprofiler";
/// The other original tools a run can name.
const MAPDAMAGE: &str = "mapdamage";
const PMDTOOLS: &str = "pmdtools";
const PMDSHODH: &str = "pmdshodh";
const BAMUTIL: &str = "bamutil";
/// What a run can write to be compared read by read ([`Run::writes`]).
const READS: &str = "reads.sam";
const SCORES: &str = "scores.tsv";
/// In the arguments of an original, the file it writes.
const OUT: &str = "{out}";
/// Files of an original tool that this tool does not write yet: the tool, the
/// file and the issue that adds it. They are not compared. None since M4-03
/// added `dnacomp.txt`.
const NOT_YET: [(&str, &str, &str); 0] = [];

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
    /// The original tool, a key of the tool manifest: DamageProfiler 1.1
    /// unless given.
    #[serde(default = "damageprofiler")]
    original: String,
    /// Arguments of the original tool, without its output folder.
    args: Vec<String>,
    /// The input the original reads on standard input: for PMDtools, which
    /// reads SAM there and writes its table to standard output.
    stdin: Option<String>,
    /// Arguments of this tool, without `-o`, when the original is not
    /// DamageProfiler 1.1. With DamageProfiler 1.1 they are `legacy` and
    /// `args`.
    #[serde(default)]
    ours: Vec<String>,
    /// `reads.sam` or `scores.tsv`, if the run compares reads or their scores.
    /// The original writes the file where its arguments have `{out}`, or to
    /// standard output if they have none; this tool gets `-o` or `--table`.
    writes: Option<String>,
    /// Identifier of the registered deviation this run shows, if any; for
    /// PMDtools, the deviations by which its table differs.
    deviation: Option<String>,
    /// Folders of the output that only this tool writes, by that deviation.
    #[serde(default)]
    only_ours: Vec<String>,
}

fn damageprofiler() -> String {
    ORIGINAL.to_owned()
}

impl Run {
    /// The command line of this tool, without the output folder.
    fn our_args(&self) -> Vec<String> {
        if self.original == ORIGINAL {
            std::iter::once("legacy".to_owned())
                .chain(self.args.iter().cloned())
                .collect()
        } else {
            self.ours.clone()
        }
    }

    /// The paths of both command lines that name inputs.
    fn inputs(&self) -> impl Iterator<Item = &String> {
        inputs(&self.args)
            .chain(inputs(&self.ours))
            .chain(self.stdin.iter())
    }

    /// For a run against PMDtools, the file below the output folder of the
    /// run that holds its table: `--platypus` writes `platypus.txt`,
    /// `--deamination` `deamination.txt`.
    fn pmdtools_file(&self) -> Option<String> {
        (self.original == PMDTOOLS && self.writes.is_none()).then(|| {
            let file = if self.args.iter().any(|arg| arg == "--platypus") {
                "platypus.txt"
            } else {
                "deamination.txt"
            };
            format!("compat/pmdtools/{file}")
        })
    }

    /// Whether a deviation of the run says that its one file differs, and not
    /// that this tool writes more folders.
    fn may_differ(&self) -> bool {
        self.original == PMDTOOLS || self.writes.is_some()
    }

    /// The options that name the output of this tool.
    fn our_output(&self) -> [String; 2] {
        let folder = output_folder(self);
        match self.writes.as_deref() {
            Some(SCORES) => ["--table".to_owned(), format!("{folder}/{SCORES}")],
            Some(file) => ["-o".to_owned(), format!("{folder}/{file}")],
            None => ["-o".to_owned(), folder],
        }
    }

    /// The folder below the output folder of the run where mapDamage's
    /// tables are: `compat/mapdamage/results_` and the name of the input
    /// without its extension, as `profile` names it.
    fn mapdamage_folder(&self) -> Option<String> {
        let input = self.args.windows(2).find(|pair| pair[0] == "-i")?[1].as_str();
        let name = input.rsplit('/').next().unwrap_or(input);
        let stem = match name.rfind('.') {
            Some(dot) if name[..dot].bytes().any(|byte| byte != b'.') => &name[..dot],
            _ => name,
        };
        Some(format!("compat/mapdamage/results_{stem}"))
    }
}

/// A table of mapDamage as it is compared: without the comment line that
/// names the program, and for `lgdistribution.txt` with the rows after the
/// line of column names in order.
fn comparable_table(name: &str, bytes: &[u8]) -> Vec<u8> {
    let text = String::from_utf8_lossy(bytes);
    let mut lines: Vec<&str> = text.split_inclusive('\n').collect();
    if lines
        .first()
        .is_some_and(|line| line.starts_with("# table produced by "))
    {
        lines.remove(0);
    }
    if name.ends_with("lgdistribution.txt")
        && let Some(header) = lines.iter().position(|line| line.starts_with("Std\t"))
    {
        let rows = &mut lines[header + 1..];
        let key = |line: &&str| -> (String, u64) {
            let mut fields = line.split('\t');
            let strand = fields.next().unwrap_or_default().to_owned();
            let length = fields
                .next()
                .and_then(|n| n.parse().ok())
                .unwrap_or(u64::MAX);
            (strand, length)
        };
        rows.sort_by_key(key);
    }
    lines.concat().into_bytes()
}

/// Reads or scores as they are compared, one line for each read.
fn comparable_reads(name: &str, bytes: &[u8]) -> Result<Vec<u8>> {
    let text = String::from_utf8_lossy(bytes);
    let mut out = String::with_capacity(text.len());
    if name.ends_with(SCORES) {
        let mut lines = text.lines();
        let header: Vec<&str> = lines.next().unwrap_or_default().split('\t').collect();
        let column = |names: [&str; 2]| {
            header
                .iter()
                .position(|column| names.contains(column))
                .with_context(|| format!("{name} has no column {}", names.join(" or ")))
        };
        let columns = [
            column(["read", "read_name"])?,
            column(["flag"; 2])?,
            column(["score", "pmds"])?,
            column(["sites", "n_sites"])?,
        ];
        for line in lines {
            let fields: Vec<&str> = line.split('\t').collect();
            let [read, flag, score, sites] =
                columns.map(|column| fields.get(column).copied().unwrap_or_default());
            // pmdshodh has no line for a read without a score.
            if score == "NA" {
                continue;
            }
            let score: f64 = score.parse().with_context(|| format!("{name}: {line}"))?;
            // Without the sign of a zero.
            let score = format!("{score:.3}").replace("-0.000", "0.000");
            out.push_str(&format!("{read}\t{flag}\t{score}\t{sites}\n"));
        }
    } else {
        for line in text.lines().filter(|line| !line.starts_with('@')) {
            let mut fields: Vec<&str> = line.split('\t').collect();
            if let Some(tags) = fields.get_mut(11..) {
                tags.sort_unstable();
            }
            out.push_str(&fields.join("\t"));
            out.push('\n');
        }
    }
    Ok(out.into_bytes())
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
    /// A run against PMDtools that states a deviation expects its one file
    /// to differ, and fails when it does not.
    fn verdict(&self, run: &Run) -> Option<String> {
        let mut problems = Vec::new();
        if self.compared() == 0 {
            problems.push("the original tool wrote no file to compare".to_string());
        }
        let stated_difference = run.may_differ() && run.deviation.is_some();
        if stated_difference && self.different.is_empty() && self.compared() > 0 {
            problems.push(format!(
                "stated to differ by {}, but the same",
                run.deviation.as_deref().unwrap_or_default()
            ));
        }
        let mut list = |what: &str, names: &[String]| {
            if !names.is_empty() {
                problems.push(format!("{what}: {}", names.join(", ")));
            }
        };
        if !stated_difference {
            list("different", &self.different);
        }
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
    /// Files of the original that this tool does not write yet ([`NOT_YET`]).
    not_yet: Vec<String>,
    problem: Option<String>,
    /// Reads this tool counted, from its summary on standard error.
    reads: Option<u64>,
    /// For a table of PMDtools that differs: the rows that differ, the rows,
    /// and the largest difference between two numbers in them.
    rows: Option<(usize, usize, f64)>,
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
        let output =
            |arg: &String| ["-o", "--output", "--outdir", "-d", "--folder"].contains(&arg.as_str());
        let next_is_out = |at: usize| run.args.get(at + 1).is_some_and(|next| next == OUT);
        ensure!(
            !run.ours.iter().any(output)
                && !run
                    .args
                    .iter()
                    .enumerate()
                    .any(|(at, arg)| output(arg) && !next_is_out(at)),
            "run `{name}`: the output folder is set by the harness"
        );
        match run.original.as_str() {
            _ if run.writes.is_some() => validate_reads(run)?,
            ORIGINAL => ensure!(
                run.ours.is_empty(),
                "run `{name}`: `ours` is for an original other than DamageProfiler 1.1, \
                 which `legacy` gets the arguments of"
            ),
            MAPDAMAGE => {
                ensure!(
                    run.ours.first().is_some_and(|command| command == "profile")
                        && run
                            .ours
                            .windows(2)
                            .any(|pair| pair == ["--emit", "mapdamage-2.2.3"]),
                    "run `{name}`: `ours` has to run `profile` with `--emit mapdamage-2.2.3`"
                );
                ensure!(
                    run.mapdamage_folder().is_some(),
                    "run `{name}`: mapDamage's arguments name no input with -i"
                );
                ensure!(
                    run.deviation.is_none(),
                    "run `{name}`: a deviation from mapDamage cannot be stated yet"
                );
            }
            PMDTOOLS => {
                ensure!(
                    run.ours.first().is_some_and(|command| command == "profile")
                        && run
                            .ours
                            .windows(2)
                            .any(|pair| pair == ["--emit", "pmdtools-0.60"]),
                    "run `{name}`: `ours` has to run `profile` with `--emit pmdtools-0.60`"
                );
                let stdin = run
                    .stdin
                    .as_ref()
                    .with_context(|| format!("run `{name}`: PMDtools reads `stdin`"))?;
                ensure!(
                    run.ours
                        .windows(2)
                        .any(|pair| pair[0] == "-i" && pair[1] == *stdin),
                    "run `{name}`: `ours` has to read `{stdin}` with -i, as PMDtools does"
                );
                let has = |arg: &str| run.args.iter().any(|a| a == arg);
                ensure!(
                    has("--deamination") != has("--platypus"),
                    "run `{name}`: PMDtools writes one table, with --deamination or --platypus"
                );
                let theirs = if has("--CpG") || has("--UDGplus") {
                    "full"
                } else if has("--UDGhalf") {
                    "half"
                } else {
                    "none"
                };
                let ours = run
                    .ours
                    .windows(2)
                    .find(|pair| pair[0] == "--treatment")
                    .map_or("none", |pair| pair[1].as_str());
                ensure!(
                    theirs == ours,
                    "run `{name}`: PMDtools counts as --treatment {theirs}, `ours` as {ours}"
                );
                ensure!(
                    run.only_ours.is_empty(),
                    "run `{name}`: `only_ours` is for DamageProfiler 1.1"
                );
            }
            other => bail!("run `{name}`: no comparison with `{other}`"),
        }
        ensure!(
            run.stdin.is_none() || run.original == PMDTOOLS,
            "run `{name}`: only PMDtools reads `stdin`"
        );
        ensure!(
            tools.contains_key(&run.original),
            "run `{name}`: no tool `{}` in the manifest",
            run.original
        );
        ensure!(
            run.stdin.is_some() || inputs(&run.args).next().is_some(),
            "run `{name}` names no input below data/ or derived/"
        );
        for input in run.inputs() {
            known(input, &made).with_context(|| format!("run `{name}`"))?;
        }
        ensure!(
            run.may_differ() || run.deviation.is_some() != run.only_ours.is_empty(),
            "run `{name}`: `deviation` and `only_ours` go together"
        );
    }
    Ok(())
}

/// Checks a run that compares reads or scores.
fn validate_reads(run: &Run) -> Result<()> {
    let name = &run.name;
    let writes = run.writes.as_deref().unwrap_or_default();
    ensure!(
        [READS, SCORES].contains(&writes),
        "run `{name}`: `writes` is {READS} or {SCORES}"
    );
    let command = match run.original.as_str() {
        PMDTOOLS | PMDSHODH => "score",
        BAMUTIL => "trim",
        other => bail!("run `{name}`: `{other}` writes no reads to compare"),
    };
    ensure!(
        run.ours.first().is_some_and(|first| first == command),
        "run `{name}`: `ours` has to run `{command}`"
    );
    let ours = |option: &str, value: &str| {
        run.ours
            .windows(2)
            .any(|pair| pair[0] == option && pair[1] == value)
    };
    ensure!(
        writes == SCORES || ours("--output-format", "sam"),
        "run `{name}`: `ours` has to write SAM with `--output-format sam`"
    );
    ensure!(
        run.args.iter().filter(|arg| *arg == OUT).count() <= 1,
        "run `{name}`: `{OUT}` is there more than once"
    );
    let input = run.stdin.as_ref().or_else(|| inputs(&run.args).next());
    ensure!(
        input.is_some_and(|input| ours("-i", input)),
        "run `{name}`: `ours` has to read the input of the original with -i"
    );
    ensure!(
        run.only_ours.is_empty(),
        "run `{name}`: `only_ours` is for DamageProfiler 1.1"
    );
    Ok(())
}

/// The derived inputs the given runs need, in the order of the plan.
fn needed<'a>(plan: &'a Plan, runs: &[&Run]) -> Vec<&'a Derived> {
    let mut wanted: BTreeSet<String> = runs
        .iter()
        .flat_map(|run| run.inputs())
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
    /// Output of gargammel, one folder per run and side.
    gargammel: PathBuf,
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
            gargammel: base.join("gargammel"),
        };
        for stale in [
            &work.original,
            &work.ours,
            &work.threaded,
            &work.logs,
            &work.multiqc,
            &work.gargammel,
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

pub(crate) fn sha256(path: &Path) -> Result<String> {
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

/// The reads this tool says it counted: the sum over the lines of its summary,
/// those of `legacy` (`N reads ... counted`) or that of `profile` (`N of M
/// records ... counted`).
fn reads_counted(stderr: &str) -> Option<u64> {
    let counts: Vec<u64> = stderr
        .lines()
        .filter(|line| {
            (line.contains(" reads") || line.contains(" records ")) && line.contains(" counted")
        })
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

fn execute(run: &Run, original: &Tool, binary: &Path, work: &Work, root: &Path) -> Result<Outcome> {
    let folder = output_folder(run);
    let mapdamage = run.original == MAPDAMAGE;
    // mapDamage writes into the folder where this tool puts its tables.
    let tables = run.mapdamage_folder().filter(|_| mapdamage);
    // PMDtools writes its table to standard output.
    let pmdtools = run.pmdtools_file();
    let original_output = match (&tables, &pmdtools) {
        _ if run.writes.is_some() => Vec::new(),
        (Some(tables), _) => vec!["-d".to_owned(), format!("{folder}/{tables}")],
        (None, Some(_)) => Vec::new(),
        (None, None) => vec!["-o".to_owned(), folder.clone()],
    };

    let mut docker = work.docker(original, false);
    docker
        .arg("--volume")
        .arg(format!("{}:/work/out", work.original.display()))
        .arg(golden::image(original))
        .args(&original.command)
        .args(run.args.iter().map(|arg| match &run.writes {
            Some(file) if arg == OUT => format!("{folder}/{file}"),
            _ => arg.clone(),
        }))
        .args(&original_output);
    if run.writes.is_some() {
        for place in [
            &work.original,
            &work.ours.join("out"),
            &work.threaded.join("out"),
        ] {
            fs::create_dir_all(place.join(&run.name))?;
        }
    }
    if let Some(stdin) = &run.stdin {
        let path = work.host(root, stdin);
        docker.stdin(fs::File::open(&path).with_context(|| format!("opening {stdin}"))?);
    }
    let label = format!("{}.original", run.name);
    let started = Instant::now();
    let original_code = run_logged(docker, &work.logs, &label)?;
    let original_seconds = started.elapsed().as_secs_f64();
    let to_stdout = run
        .writes
        .as_ref()
        .filter(|_| !run.args.iter().any(|arg| arg == OUT));
    if let Some(file) = pmdtools.as_ref().or(to_stdout) {
        let target = work.original.join(&run.name).join(file);
        fs::create_dir_all(target.parent().expect("a file in a folder"))?;
        fs::copy(work.logs.join(format!("{label}.stdout")), &target)?;
    }

    let mut ours = Command::new(binary);
    ours.current_dir(&work.ours)
        .args(run.our_args())
        .args(run.our_output())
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
        .args(run.our_args())
        .args(run.our_output())
        .args(["--threads", &THREADS.to_string()])
        .stdin(Stdio::null());
    let threaded_code = run_logged(threaded, &work.logs, &format!("{}.ours-threads", run.name))?;
    let threaded_stderr =
        fs::read_to_string(work.logs.join(format!("{}.ours-threads.stderr", run.name)))
            .unwrap_or_default();

    // The plots of both tools are drawn differently: they are compared by
    // name only, and left out of the comparison of the files with the log.
    let ignored = |name: &str| original.ignore.iter().any(|suffix| name.ends_with(suffix));
    let plots = |files: &BTreeMap<String, Vec<u8>>| -> Vec<String> {
        files
            .keys()
            .filter(|name| name.ends_with(".svg") || name.ends_with(".pdf"))
            .cloned()
            .collect()
    };
    let mut original_files = golden::read_tree(&work.original.join(&run.name))?;
    let mut all_ours = golden::read_tree(&work.ours.join(&folder))?;
    if run.writes.is_some() {
        for files in [&mut original_files, &mut all_ours] {
            for (name, bytes) in files.iter_mut() {
                *bytes = comparable_reads(name, bytes)?;
            }
        }
    }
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
    let mut not_yet = Vec::new();
    if let Some(file) = &pmdtools {
        // Of this tool's output only the file with PMDtools' table.
        our_files.retain(|name, _| name == file);
    }
    if let Some(tables) = &tables {
        // Of this tool's output only the tables in mapDamage's layout.
        let prefix = format!("{tables}/");
        our_files.retain(|name, _| name.starts_with(&prefix));
        original_files.retain(|name, _| {
            let later = NOT_YET.iter().any(|(tool, file, _)| {
                *tool == run.original && name.strip_prefix(&prefix) == Some(*file)
            });
            if later {
                not_yet.push(name.clone());
            }
            !later
        });
        for files in [&mut original_files, &mut our_files] {
            for (name, bytes) in files.iter_mut() {
                *bytes = comparable_table(name, bytes);
            }
        }
    }
    let comparison = Comparison::of(&original_files, &our_files);
    let rows = pmdtools
        .as_ref()
        .or(run.writes.as_ref())
        .filter(|file| comparison.different.contains(file))
        .map(|file| {
            let (original, ours) = (&original_files[file], &our_files[file]);
            if run.writes.is_some() {
                reads_that_differ(original, ours)
            } else {
                rows_that_differ(original, ours)
            }
        });
    // What is left of a file of reads is one line for each.
    let compared_reads = run.writes.as_ref().map(|file| {
        let lines = |bytes: &Vec<u8>| bytes.iter().filter(|byte| **byte == b'\n').count();
        original_files.get(file).map_or(0, lines) as u64
    });

    let mut problems = Vec::new();
    if original_code != Some(0) {
        problems.push(format!("the original tool ended with {original_code:?}"));
    }
    if our_code != Some(0) {
        problems.push(format!("this tool ended with {our_code:?}"));
    }
    problems.extend(comparison.verdict(run));
    if compared_reads == Some(0) {
        problems.push("the original tool wrote no read".to_owned());
    }
    if run.original == ORIGINAL
        && original_code == Some(0)
        && our_code == Some(0)
        && original_plots != our_plots
    {
        problems.push(format!(
            "the plot files have other names: {original_plots:?} and {our_plots:?}"
        ));
    }
    let mut threaded_files = golden::read_tree(&work.threaded.join(&folder))?;
    if run.writes.is_some() {
        for (name, bytes) in &mut threaded_files {
            *bytes = comparable_reads(name, bytes)?;
        }
    }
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
        not_yet,
        problem: (!problems.is_empty()).then(|| problems.join("; ")),
        reads: compared_reads.or_else(|| reads_counted(&stderr)),
        rows,
        original_seconds,
        our_seconds,
    })
}

/// How two files of reads or scores differ, as [`comparable_reads`] gives
/// them: the lines of the longer one that the other does not have, its lines,
/// and the largest difference between two scores of the same read, 0 for
/// files without scores.
fn reads_that_differ(original: &[u8], ours: &[u8]) -> (usize, usize, f64) {
    let (original, ours) = (
        String::from_utf8_lossy(original),
        String::from_utf8_lossy(ours),
    );
    let count = |text: &str| {
        let mut lines: BTreeMap<String, usize> = BTreeMap::new();
        for line in text.lines() {
            *lines.entry(line.to_owned()).or_default() += 1;
        }
        lines
    };
    let (a, b) = (count(&original), count(&ours));
    let missing = |from: &BTreeMap<String, usize>, of: &BTreeMap<String, usize>| -> usize {
        of.iter()
            .map(|(line, n)| n.saturating_sub(from.get(line).copied().unwrap_or(0)))
            .sum()
    };
    let differing = missing(&a, &b).max(missing(&b, &a));
    let total = original.lines().count().max(ours.lines().count());
    let largest = original
        .lines()
        .zip(ours.lines())
        .filter_map(|(a, b)| {
            let (a, b): (Vec<&str>, Vec<&str>) = (a.split('\t').collect(), b.split('\t').collect());
            // The four columns of the scores of one read.
            (a.len() == 4 && b.len() == 4 && a[..2] == b[..2])
                .then(|| Some((a[2].parse::<f64>().ok()? - b[2].parse::<f64>().ok()?).abs()))?
        })
        .fold(0.0, f64::max);
    (differing, total, largest)
}

/// How two tables of PMDtools differ: the rows after the header that differ,
/// the rows, and the largest difference between two numbers in the same
/// place. A field that is no number counts as a difference of 1.
fn rows_that_differ(original: &[u8], ours: &[u8]) -> (usize, usize, f64) {
    let (original, ours) = (
        String::from_utf8_lossy(original),
        String::from_utf8_lossy(ours),
    );
    let (original, ours): (Vec<&str>, Vec<&str>) =
        (original.lines().collect(), ours.lines().collect());
    let rows = original.len().max(ours.len()).saturating_sub(1);
    let (mut differing, mut largest) = (0, 0.0_f64);
    for row in 1..=rows {
        let (a, b) = (original.get(row).copied(), ours.get(row).copied());
        if a == b {
            continue;
        }
        differing += 1;
        let (a, b) = (a.unwrap_or_default(), b.unwrap_or_default());
        let (a, b): (Vec<&str>, Vec<&str>) = (a.split('\t').collect(), b.split('\t').collect());
        for field in 0..a.len().max(b.len()) {
            let (x, y) = (a.get(field).copied(), b.get(field).copied());
            if x == y {
                continue;
            }
            let number = |text: Option<&str>| text.and_then(|text| text.trim().parse::<f64>().ok());
            largest = largest.max(match (number(x), number(y)) {
                (Some(x), Some(y)) => (x - y).abs(),
                _ => 1.0,
            });
        }
    }
    (differing, rows, largest)
}

/// What MultiQC made of both sides.
struct Downstream {
    /// Output folders it was given, per side.
    folders: usize,
    /// Samples its DamageProfiler and its mapDamage module reported, per side.
    samples: (usize, usize),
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

/// The samples of MultiQC's DamageProfiler module and of its mapDamage
/// module, which has them in the general statistics only.
fn samples(data: &serde_json::Value) -> (usize, usize) {
    let count = |pointer: &str| {
        data.pointer(pointer)
            .and_then(serde_json::Value::as_object)
            .map_or(0, serde_json::Map::len)
    };
    (
        count("/report_saved_raw_data/multiqc_damageprofiler_metrics"),
        count("/report_general_stats_data/mapdamage"),
    )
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

    // MultiQC's mapDamage module takes every folder with a 5' frequency file
    // as a sample, and DamageProfiler writes one into each of its folders too.
    let (mut damageprofiler, mut mapdamage) = (0, 0);
    for run in runs {
        for name in golden::read_tree(&work.original.join(&run.name))?.keys() {
            damageprofiler += usize::from(name.ends_with("dmgprof.json"));
            mapdamage += usize::from(name.rsplit('/').next() == Some("5pCtoT_freq.txt"));
        }
    }
    let expected = (damageprofiler, mapdamage);
    let (entries, differing) = differing_entries(&parsed[0], &parsed[1])?;
    let found = (samples(&parsed[0]), samples(&parsed[1]));
    let mut problems = Vec::new();
    if found != (expected, expected) {
        problems.push(format!(
            "{damageprofiler} dmgprof.json files and {mapdamage} 5pCtoT_freq.txt files, but \
             MultiQC reports {:?} samples for the original and {:?} for this tool",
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

/// What gargammel made of the tables of mapDamage and of this tool.
struct Gargammel {
    /// Runs whose two tables it read.
    tables: usize,
    /// Runs on whose two tables it stopped alike.
    stopped: Vec<String>,
    problem: Option<String>,
}

/// The modes of gargammel's `mapDamage2prof`: the profiles of a
/// single-stranded library, of a double-stranded one, and of both
/// substitutions at both ends.
const PROFILE_MODES: [&str; 3] = ["single", "double", "both"];
/// The protocols of `deamSim -mapdamage`.
const PROTOCOLS: [&str; 2] = ["single", "double"];
/// The fragments `deamSim` puts damage on.
const FRAGMENTS: &str = "tests/fixtures/downstream/fragments.fa";
/// The files gargammel writes from one table.
const GARGAMMEL_FILES: usize = 2 * PROFILE_MODES.len() + PROTOCOLS.len();

/// gargammel's `mapDamage2prof` and `deamSim -mapdamage` on the
/// `misincorporation.txt` of each side of the runs against mapDamage. Each has
/// to end in the same way on both, with the same messages and the same files.
/// gargammel 1.3.1 takes the fourth line of a table for its column names, and
/// stops on a table of mapDamage's `-Q`, whose fourth line is a comment; it
/// has to stop alike on the table of `--min-baseq`.
fn gargammel(
    runs: &[&Run],
    profiles: &Tool,
    deamsim: &Tool,
    work: &Work,
    root: &Path,
) -> Result<Gargammel> {
    let mut problems = Vec::new();
    let mut stopped = Vec::new();
    let mut tables = 0;
    for run in runs.iter().filter(|run| run.original == MAPDAMAGE) {
        let folder = run.mapdamage_folder().context("a run against mapDamage")?;
        // What gargammel did on each side: its files, its messages and how it
        // ended, and how many of its programs failed.
        let mut sides = Vec::new();
        for (side, tree) in [
            ("original", work.original.join(&run.name)),
            ("ours", work.ours.join(output_folder(run))),
        ] {
            let target = work.gargammel.join(&run.name).join(side);
            fs::create_dir_all(&target)?;
            fs::copy(
                tree.join(&folder).join("misincorporation.txt"),
                target.join("misincorporation.txt"),
            )
            .with_context(|| format!("{}: the {side} table", run.name))?;
            fs::copy(root.join(FRAGMENTS), target.join("fragments.fa"))?;
            let mut failures = 0;
            // Runs one program of gargammel in `target`, and keeps how it
            // ended and its messages there.
            let mut run_in_target = |tool: &Tool, name: &str, args: &[&str]| -> Result<()> {
                let mut docker = golden::docker(tool);
                docker
                    .arg("--volume")
                    .arg(format!("{}:/work", target.display()))
                    .args(["--workdir", "/work"])
                    .stdin(Stdio::null())
                    .arg(golden::image(tool))
                    .args(&tool.command)
                    .args(args);
                let label = format!("{}.{name}.{side}", run.name);
                let code = run_logged(docker, &work.logs, &label)?;
                failures += usize::from(code != Some(0));
                fs::write(target.join(format!("{name}.exit")), format!("{code:?}"))?;
                fs::copy(
                    work.logs.join(format!("{label}.stderr")),
                    target.join(format!("{name}.stderr")),
                )?;
                fs::copy(
                    work.logs.join(format!("{label}.stdout")),
                    target.join(format!("{name}.stdout")),
                )?;
                Ok(())
            };
            for mode in PROFILE_MODES {
                let (five, three) = (format!("{mode}.5p.prof"), format!("{mode}.3p.prof"));
                run_in_target(
                    profiles,
                    &format!("mapdamage2prof-{mode}"),
                    &[
                        &format!("-{mode}"),
                        "-5p",
                        &five,
                        "-3p",
                        &three,
                        "misincorporation.txt",
                    ],
                )?;
            }
            for protocol in PROTOCOLS {
                run_in_target(
                    deamsim,
                    &format!("deamsim-{protocol}"),
                    &[
                        "-mapdamage",
                        "misincorporation.txt",
                        protocol,
                        "--seed",
                        "1",
                        "fragments.fa",
                    ],
                )?;
            }
            let mut files = golden::read_tree(&target)?;
            files.retain(|name, _| name != "misincorporation.txt" && name != "fragments.fa");
            // The profiles, and the damaged fragments on standard output.
            let outputs = files
                .iter()
                .filter(|(name, bytes)| {
                    (name.ends_with(".prof")
                        || (name.starts_with("deamsim-") && name.ends_with(".stdout")))
                        && !bytes.is_empty()
                })
                .count();
            if failures == 0 && outputs != GARGAMMEL_FILES {
                problems.push(format!(
                    "{}: gargammel wrote {outputs} of {GARGAMMEL_FILES} files from the {side} table",
                    run.name
                ));
            }
            sides.push((files, failures));
        }
        tables += 1;
        let (original, ours) = (&sides[0], &sides[1]);
        if original.0 != ours.0 {
            problems.push(format!(
                "{}: on the table of this tool gargammel did otherwise: {}",
                run.name,
                unequal(&original.0, &ours.0).join(", ")
            ));
        } else if original.1 > 0 {
            stopped.push(run.name.clone());
        }
    }
    Ok(Gargammel {
        tables,
        stopped,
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

/// The name of an original tool in the record.
fn tool_name(key: &str) -> &str {
    match key {
        ORIGINAL => "DamageProfiler",
        MAPDAMAGE => "mapDamage",
        PMDTOOLS => "PMDtools",
        PMDSHODH => "pmdshodh",
        BAMUTIL => "bamUtil",
        other => other,
    }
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
    gargammel: &Gargammel,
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

    let against = |key: &str| {
        let (runs, files) = runs
            .iter()
            .filter(|(run, _)| run.original == key)
            .fold((0, 0), |(runs, files), (_, outcome)| {
                (runs + 1, files + outcome.comparison.compared())
            });
        let name = format!("{} {}", tool_name(key), tools[key].version);
        (runs, files, name)
    };
    let (dp_runs, dp_files, dp_name) = against(ORIGINAL);
    let (md_runs, md_files, md_name) = against(MAPDAMAGE);
    let (pm_runs, pm_files, pm_name) = against(PMDTOOLS);
    let (ps_runs, ps_files, ps_name) = against(PMDSHODH);
    let (bu_runs, bu_files, bu_name) = against(BAMUTIL);

    let mut text = String::new();
    writeln!(text, "# Differential runs on real data\n")?;
    writeln!(
        text,
        "Written by `cargo xtask differential --record` on {date}. Do not edit by hand: change [runs.toml](runs.toml) and run the command again.\n"
    )?;
    writeln!(
        text,
        "Each run gives an original tool and this tool the same input, in directories where the input has the same path, and compares the files the original writes, byte for byte. Against {dp_name}, `damageprofiler-rs legacy` gets the same arguments, and every file DamageProfiler writes is compared except its log and its plots. Against {md_name}, `damageprofiler-rs profile` writes mapDamage's tables with `--emit mapdamage-2.2.3`, and mapDamage is told to write into the folder where `profile` puts them; the tables are compared without their first line, which names the program, and the rows of `lgdistribution.txt` in the order of strand and length, since mapDamage writes them in the order it first saw them. Its plots and its log are not compared. Against {pm_name}, which reads SAM on standard input and writes one table to standard output, `profile` gets the same SAM file and writes PMDtools' files with `--emit pmdtools-0.60`, and the table is compared with the file of the same name; a run can state deviations of PMDtools by which that file differs, and the record says by how much. Some runs compare reads or their PMD scores: those of {pm_name} and {ps_name} with those of `score`, and those of `trimBam` of {bu_name} with those of `trim`. Reads are compared in every field and tag, with the tags in the order of their names and without the header; scores to three decimals, with the number of bases they come from. The datasets are those of [data/datasets.toml](../../data/datasets.toml).\n"
    )?;
    writeln!(text, "## Result\n")?;
    writeln!(
        text,
        "- {} runs, {files} files of the original tools compared, **{identical} identical**: {dp_runs} runs against {dp_name} with {dp_files} files, {md_runs} against {md_name} with {md_files} files, {pm_runs} against {pm_name} with {pm_files} files, {ps_runs} against {ps_name} with {ps_files}, {bu_runs} against {bu_name} with {bu_files}. The runs counted or compared {} reads together; a file that several runs use counts in each.",
        runs.len(),
        grouped(reads)
    )?;
    for (tool, file, issue) in NOT_YET {
        let left: usize = runs
            .iter()
            .filter(|(run, _)| run.original == tool)
            .map(|(_, outcome)| outcome.not_yet.len())
            .sum();
        if left > 0 {
            writeln!(
                text,
                "- `{file}` of {}, written in {left} runs, is not compared: this tool writes it from {issue}.",
                tool_name(tool)
            )?;
        }
    }
    for (run, outcome) in runs {
        if let (Some(deviation), Some((differing, rows, largest)), Some(file)) =
            (&run.deviation, outcome.rows, &run.writes)
        {
            writeln!(
                text,
                "- `{}` shows the registered {} {deviation} ([docs/deviations.md](../../docs/deviations.md)): {} of the {} reads of `{file}` {}{}.",
                run.name,
                if deviation.contains(',') {
                    "deviations"
                } else {
                    "deviation"
                },
                grouped(differing as u64),
                grouped(rows as u64),
                if differing == 1 { "differs" } else { "differ" },
                if file == SCORES {
                    format!(", their scores by at most {largest:.3}")
                } else {
                    String::new()
                }
            )?;
        } else if let (Some(deviation), Some((differing, rows, largest)), Some(file)) =
            (&run.deviation, outcome.rows, run.pmdtools_file())
        {
            writeln!(
                text,
                "- `{}` shows the registered {} {deviation} of PMDtools ([docs/deviations.md](../../docs/deviations.md#pmdtools-060)): {differing} of the {rows} rows of `{}` {}, by at most {largest:.5}.",
                run.name,
                if deviation.contains(',') {
                    "deviations"
                } else {
                    "deviation"
                },
                file.rsplit('/').next().unwrap_or(&file),
                if differing == 1 { "differs" } else { "differ" }
            )?;
        } else if let Some(deviation) = &run.deviation {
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
        "- MultiQC read the {} output folders of the runs against DamageProfiler and mapDamage without a registered deviation from both tools and reported {} samples of DamageProfiler and {} of mapDamage for each: its mapDamage module also reads the frequency files that DamageProfiler writes. The {} entries of `multiqc_data.json` other than the time of the run are equal: general statistics, the data of every plot, the saved raw data and the list of sources.\n",
        downstream.folders, downstream.samples.0, downstream.samples.1, downstream.entries
    )?;
    if gargammel.tables > 0 {
        writeln!(
            text,
            "- gargammel {} read the `misincorporation.txt` of mapDamage and of this tool in the {} runs against mapDamage without a registered deviation: `mapDamage2prof` with `-single`, `-double` and `-both`, and `deamSim -mapdamage` with the protocols `single` and `double`, seed 1, on the 500 fragments of [`tests/fixtures/downstream/fragments.fa`](../fixtures/downstream/fragments.fa). Each program ended the same way on both tables, with the same messages, and the {GARGAMMEL_FILES} files it wrote from each table are the same for both.{}\n",
            tools["mapdamage2prof"].version,
            gargammel.tables,
            if gargammel.stopped.is_empty() {
                String::new()
            } else {
                format!(
                    " In {} it stopped on both tables with the same message: they have a fourth comment line, for the bases of low quality left out (mapDamage's `-Q`, `--min-baseq` of this tool), and gargammel takes the fourth line of a table for its column names.",
                    gargammel
                        .stopped
                        .iter()
                        .map(|name| format!("`{name}`"))
                        .collect::<Vec<_>>()
                        .join(", ")
                )
            }
        )?;
    }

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
    if md_runs > 0 {
        text.push_str(&pinned("mapDamage", &tools[MAPDAMAGE]));
    }
    if pm_runs > 0 {
        text.push_str(&pinned("PMDtools", &tools[PMDTOOLS]));
    }
    if ps_runs > 0 {
        text.push_str(&pinned("pmdshodh", &tools[PMDSHODH]));
    }
    if bu_runs > 0 {
        text.push_str(&pinned("bamUtil", &tools[BAMUTIL]));
    }
    text.push_str(&pinned(
        "samtools, for the derived inputs",
        &tools["samtools"],
    ));
    text.push_str(&pinned("MultiQC", &tools["multiqc"]));
    if gargammel.tables > 0 {
        text.push_str(&pinned(
            "gargammel: `mapDamage2prof` and `deamSim`",
            &tools["mapdamage2prof"],
        ));
    }

    writeln!(text, "\n## Runs\n")?;
    writeln!(
        text,
        "The command of DamageProfiler 1.1 is `damageprofiler` followed by its arguments below and `-o out/<run>`, and that of this tool `damageprofiler-rs legacy` followed by the same. The command of mapDamage 2.2.3 is `mapDamage` followed by its arguments and `-d out/<run>/compat/mapdamage/results_<input>`, where `<input>` is the name of the input without its extension, and that of this tool `damageprofiler-rs` followed by its arguments and `-o out/<run>`. The command of PMDtools 0.60 is `pmdtools` followed by its arguments, with `< input` on standard input, and its standard output is `out/<run>/compat/pmdtools/deamination.txt`, or `platypus.txt` with `--platypus`. In a run that compares reads or scores, the output is `out/<run>/reads.sam` or `out/<run>/scores.tsv`: for the original in place of `{{out}}`, or its standard output, and for this tool with `-o` or `--table`.\n"
    )?;
    writeln!(
        text,
        "| Run | What it covers | Original | Its arguments | Arguments of this tool | Reads | Files compared | Identical |\n| --- | --- | --- | --- | --- | ---: | ---: | ---: |"
    )?;
    let code = |line: String| format!("`{}`", line.replace('|', "\\|"));
    for (run, outcome) in runs {
        writeln!(
            text,
            "| `{}` | {} | {} | {} | {} | {} | {} | {} |",
            run.name,
            run.covers,
            tool_name(&run.original),
            match &run.stdin {
                Some(stdin) => code(format!("{} < {stdin}", shell_line(&run.args))),
                None => code(shell_line(&run.args)),
            },
            if run.original == ORIGINAL {
                "`legacy` and the same".to_owned()
            } else {
                code(shell_line(&run.ours))
            },
            outcome.reads.map_or("?".to_string(), grouped),
            outcome.comparison.compared(),
            outcome.comparison.identical.len()
        )?;
    }

    writeln!(text, "\n## Inputs\n")?;
    writeln!(text, "| File | SHA-256 | Made by |\n| --- | --- | --- |")?;
    let used: BTreeSet<&String> = runs.iter().flat_map(|(run, _)| run.inputs()).collect();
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
            format!("`{tool} {}`", shell_line(&derived.args).replace('|', "\\|"))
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
/// The name of every run of the plan and command lines of this tool on its
/// input, without the output folder, for other tasks that run this tool on
/// the same data. For a run against DamageProfiler 1.1 they are `legacy`
/// with its arguments and `profile` with its input and reference, for another
/// run the arguments of this tool.
pub(crate) fn runs(root: &Path) -> Result<Vec<(String, Vec<Vec<String>>)>> {
    let plan: Plan = toml::from_str(
        &fs::read_to_string(root.join(PLAN)).with_context(|| format!("reading {PLAN}"))?,
    )
    .with_context(|| format!("parsing {PLAN}"))?;
    Ok(plan
        .run
        .into_iter()
        .map(|run| {
            let mut commands = vec![run.our_args()];
            if run.original == ORIGINAL {
                let mut profile = vec!["profile".to_owned()];
                for pair in run.args.windows(2) {
                    if pair[0] == "-i" || pair[0] == "-r" {
                        profile.extend(pair.iter().cloned());
                    }
                }
                commands.push(profile);
            }
            (run.name, commands)
        })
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
    let multiqc_tool = tools
        .get("multiqc")
        .context("no tool `multiqc` in the manifest")?;
    let profiles_tool = tools
        .get("mapdamage2prof")
        .context("no tool `mapdamage2prof` in the manifest")?;
    let deamsim_tool = tools
        .get("deamsim")
        .context("no tool `deamsim` in the manifest")?;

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
        .flat_map(|run| run.inputs())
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
    let originals: BTreeSet<&str> = runs.iter().map(|run| run.original.as_str()).collect();
    for tool in originals
        .iter()
        .map(|name| &tools[*name])
        .chain([multiqc_tool, profiles_tool, deamsim_tool])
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
        let outcome = execute(run, &tools[&run.original], &binary, &work, &root)
            .with_context(|| format!("run {}", run.name))?;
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
        if let Some((differing, rows, largest)) = outcome.rows {
            let what = if run.writes.is_some() {
                "reads"
            } else {
                "rows"
            };
            println!("          {differing} of {rows} {what} differ, by at most {largest:.5}");
        }
        if let Some(problem) = &outcome.problem {
            println!("          {problem}");
        }
        outcomes.push((*run, outcome));
    }

    // MultiQC reads the files of DamageProfiler and mapDamage.
    let plain: Vec<&Run> = runs
        .iter()
        .copied()
        .filter(|run| {
            run.deviation.is_none() && [ORIGINAL, MAPDAMAGE].contains(&run.original.as_str())
        })
        .collect();
    let downstream = if plain.is_empty() {
        // MultiQC has nothing to read that both tools are expected to write alike.
        Downstream {
            folders: 0,
            samples: (0, 0),
            entries: 0,
            problem: None,
        }
    } else {
        multiqc(&plain, multiqc_tool, &work)?
    };
    match &downstream.problem {
        None if plain.is_empty() => {
            println!(
                "skipped   MultiQC: no chosen run against DamageProfiler or mapDamage without a \
                 registered deviation"
            );
        }
        None => println!(
            "identical MultiQC: {} samples of DamageProfiler and {} of mapDamage from {} folders, \
             {} entries of multiqc_data.json",
            downstream.samples.0, downstream.samples.1, downstream.folders, downstream.entries
        ),
        Some(problem) => println!("FAILED    MultiQC: {problem}"),
    }

    // gargammel reads the tables of mapDamage and of this tool.
    let gargammel = gargammel(&plain, profiles_tool, deamsim_tool, &work, &root)?;
    match &gargammel.problem {
        None if gargammel.tables == 0 => {
            println!("skipped   gargammel: no chosen run against mapDamage without a deviation");
        }
        None => println!(
            "identical gargammel: {GARGAMMEL_FILES} files from each of {} pairs of tables{}",
            gargammel.tables,
            if gargammel.stopped.is_empty() {
                String::new()
            } else {
                format!("; stopped alike on {}", gargammel.stopped.join(", "))
            }
        ),
        Some(problem) => println!("FAILED    gargammel: {problem}"),
    }

    let failed: Vec<&str> = outcomes
        .iter()
        .filter(|(_, outcome)| outcome.problem.is_some())
        .map(|(run, _)| run.name.as_str())
        .chain(downstream.problem.as_ref().map(|_| "MultiQC"))
        .chain(gargammel.problem.as_ref().map(|_| "gargammel"))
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
            &gargammel,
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

/// Arguments as a shell reads them: each as it is when it has only
/// characters that no shell treats specially, otherwise in single quotes.
fn shell_line(args: &[String]) -> String {
    let word = |arg: &String| {
        let plain = !arg.is_empty()
            && arg
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || b"_-./=:,+@%".contains(&b));
        if plain {
            arg.clone()
        } else {
            format!("'{}'", arg.replace('\'', r"'\''"))
        }
    };
    args.iter().map(word).collect::<Vec<_>>().join(" ")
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
            original: ORIGINAL.into(),
            args: vec!["-i".into(), "data/a/b.bam".into()],
            writes: None,
            stdin: None,
            ours: Vec::new(),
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
        const OURS: &str =
            "ours = [\"profile\", \"-i\", \"data/a/b.bam\", \"--emit\", \"mapdamage-2.2.3\"]";
        assert_eq!(
            check(&format!(
                "{run}original = \"mapdamage\"\nargs = [\"-i\", \"data/a/b.bam\"]\n{OURS}"
            )),
            Ok(())
        );
        let pmdtools = format!("{run}original = \"pmdtools\"\nstdin = \"data/a/b.bam\"\n");
        const PMD_OURS: &str =
            "ours = [\"profile\", \"-i\", \"data/a/b.bam\", \"--emit\", \"pmdtools-0.60\"";
        assert_eq!(
            check(&format!(
                "{pmdtools}args = [\"--deamination\", \"--UDGhalf\"]\n{PMD_OURS}, \"--treatment\", \"half\"]\ndeviation = \"D-28\""
            )),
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
            (
                format!("{run}args = [\"-i\", \"data/a/b.bam\"]\nours = [\"profile\"]"),
                "`ours` is for an original other than",
            ),
            (
                format!("{run}original = \"mapdamage\"\nargs = [\"-i\", \"data/a/b.bam\"]"),
                "has to run `profile` with `--emit mapdamage-2.2.3`",
            ),
            (
                format!(
                    "{run}original = \"mapdamage\"\nargs = [\"-i\", \"data/a/b.bam\", \"-d\", \"x\"]\n{OURS}"
                ),
                "set by the harness",
            ),
            (
                format!("{run}original = \"mapdamage\"\nargs = [\"data/a/b.bam\"]\n{OURS}"),
                "name no input with -i",
            ),
            (
                format!(
                    "{run}original = \"mapdamage\"\nargs = [\"-i\", \"data/a/b.bam\"]\n{OURS}\ndeviation = \"D-1\"\nonly_ours = [\"x\"]"
                ),
                "cannot be stated yet",
            ),
            (
                format!("{run}original = \"samtools\"\nargs = [\"-i\", \"data/a/b.bam\"]"),
                "no comparison with `samtools`",
            ),
            (
                format!("{pmdtools}args = [\"--deamination\"]"),
                "has to run `profile` with `--emit pmdtools-0.60`",
            ),
            (
                format!("{run}original = \"pmdtools\"\nargs = [\"--deamination\"]\n{PMD_OURS}]"),
                "PMDtools reads `stdin`",
            ),
            (
                format!(
                    "{run}original = \"pmdtools\"\nstdin = \"data/a/b.bam\"\nargs = [\"--deamination\"]\nours = [\"profile\", \"--emit\", \"pmdtools-0.60\"]"
                ),
                "has to read `data/a/b.bam` with -i",
            ),
            (
                format!("{pmdtools}args = [\"--deamination\", \"--platypus\"]\n{PMD_OURS}]"),
                "one table",
            ),
            (
                format!("{pmdtools}args = [\"--deamination\", \"--CpG\"]\n{PMD_OURS}]"),
                "PMDtools counts as --treatment full, `ours` as none",
            ),
            (
                format!(
                    "{pmdtools}args = [\"--deamination\"]\n{PMD_OURS}]\ndeviation = \"D-29\"\nonly_ours = [\"x\"]"
                ),
                "`only_ours` is for DamageProfiler 1.1",
            ),
            (
                format!("{run}args = [\"-i\", \"data/a/b.bam\"]\nstdin = \"data/a/b.bam\""),
                "only PMDtools reads `stdin`",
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
    fn the_tables_of_mapdamage_are_compared_without_their_first_line() {
        let table = "# table produced by X\n# using mapped file a.bam\nStd\tLength\tOccurences \n-\t40\t1\n+\t100\t2\n+\t31\t5\n";
        assert_eq!(
            String::from_utf8(comparable_table("x/lgdistribution.txt", table.as_bytes())).unwrap(),
            "# using mapped file a.bam\nStd\tLength\tOccurences \n+\t31\t5\n+\t100\t2\n-\t40\t1\n"
        );
        // Other tables keep the order of their rows, and a table without
        // comments its first line.
        assert_eq!(
            comparable_table("x/5pCtoT_freq.txt", b"pos\t5pC>T\n2\t0\n1\t0\n"),
            b"pos\t5pC>T\n2\t0\n1\t0\n"
        );
        let mut run = a_run(&[]);
        run.args = vec![
            "--no-stats".into(),
            "-i".into(),
            "data/a/JK2782.mapped.bam".into(),
        ];
        assert_eq!(
            run.mapdamage_folder().as_deref(),
            Some("compat/mapdamage/results_JK2782.mapped")
        );
        assert_eq!(run.our_args()[..2], ["legacy", "--no-stats"]);
    }

    #[test]
    fn reads_are_compared_whatever_the_order_of_their_tags() {
        let one = "@HD\tVN:1.6\nr\t0\tc\t1\t9\t2M\t*\t0\t0\tAC\tII\tNM:i:0\tMD:Z:2\n";
        let other = "@PG\tID:x\nr\t0\tc\t1\t9\t2M\t*\t0\t0\tAC\tII\tMD:Z:2\tNM:i:0\n";
        let of = |text: &str| comparable_reads("x/reads.sam", text.as_bytes()).unwrap();
        assert_eq!(of(one), of(other));
        assert_ne!(of(one), of(&other.replace("AC", "AN")));
        assert_ne!(of(one), of(&other.replace("MD:Z:2", "MD:Z:1A")));
        // Reads without tags stay as they are.
        assert_eq!(of("r\t4\t*\n"), b"r\t4\t*\n");
    }

    #[test]
    fn scores_are_compared_to_three_decimals() {
        let of = |text: &str| comparable_reads("scores.tsv", text.as_bytes());
        let ours = of(
            "read\tflag\treference\tposition\tscore\tsites\na\t0\tc\t1\t1.235\t4\nb\t4\t*\t0\tNA\t0\nc\t0\tc\t1\t-0.0\t0\n",
        );
        let theirs = of("read_name\tflag\tpmds\tn_sites\na\t0\t1.23456\t4\nc\t0\t0\t0\n");
        let ours = ours.unwrap();
        assert_eq!(ours, theirs.unwrap());
        assert_eq!(ours, b"a\t0\t1.235\t4\nc\t0\t0.000\t0\n");
        assert!(of("read\tflag\n").is_err());
    }

    #[test]
    fn the_reads_that_differ_are_counted() {
        let a = b"a\t0\t1.000\t4\nb\t0\t2.000\t4\nc\t0\t3.000\t4\n";
        let b = b"a\t0\t1.000\t4\nb\t0\t2.500\t4\nc\t0\t3.000\t5\n";
        assert_eq!(reads_that_differ(a, a), (0, 3, 0.0));
        assert_eq!(reads_that_differ(a, b), (2, 3, 0.5));
        // A read that one of them does not have, also if it is there twice.
        assert_eq!(reads_that_differ(b"x\nx\n", b"x\n"), (1, 2, 0.0));
        assert_eq!(reads_that_differ(b"", b"x\n"), (1, 1, 0.0));
    }

    #[test]
    fn a_run_that_compares_reads_is_checked() {
        let text = |values: &[&str]| values.iter().map(|v| (*v).to_owned()).collect::<Vec<_>>();
        let good = || {
            let mut run = a_run(&[]);
            run.deviation = None;
            run.original = BAMUTIL.into();
            run.writes = Some(READS.into());
            run.args = text(&["data/a.bam", OUT, "2"]);
            run.ours = text(&["trim", "-i", "data/a.bam", "--output-format", "sam"]);
            run
        };
        validate_reads(&good()).unwrap();
        assert_eq!(
            good().our_output()[1],
            format!("{}/reads.sam", output_folder(&good()))
        );
        let mistakes: [fn(&mut Run); 6] = [
            |run| run.writes = Some("reads.bam".into()),
            |run| run.original = MAPDAMAGE.into(),
            |run| run.ours[0] = "score".into(),
            |run| run.ours[2] = "data/b.bam".into(),
            |run| run.ours[4] = "bam".into(),
            |run| run.args.push(OUT.into()),
        ];
        for (number, mistake) in mistakes.iter().enumerate() {
            let mut run = good();
            mistake(&mut run);
            assert!(validate_reads(&run).is_err(), "{number}");
        }
    }

    #[test]
    fn arguments_are_quoted_where_a_shell_would_split_them() {
        let args = [
            "view",
            "-e",
            r#"qlen > 30 && cigar =~ "^[0-9]+M$""#,
            "it's",
            "",
            "derived/a_b.sam",
        ]
        .map(String::from);
        assert_eq!(
            shell_line(&args),
            r#"view -e 'qlen > 30 && cigar =~ "^[0-9]+M$"' 'it'\''s' '' derived/a_b.sam"#
        );
    }

    #[test]
    fn a_table_of_pmdtools_may_differ_as_stated() {
        let mut run = a_run(&[]);
        run.original = PMDTOOLS.into();
        run.args = vec!["--platypus".into()];
        assert_eq!(
            run.pmdtools_file().as_deref(),
            Some("compat/pmdtools/platypus.txt")
        );
        run.args = vec!["--deamination".into(), "--CpG".into()];
        let file = "compat/pmdtools/deamination.txt";
        assert_eq!(run.pmdtools_file().as_deref(), Some(file));
        let theirs = tree(&[(file, "z\tCT\n0\t0.1\t\n1\t0.2\t\n2\tx\t\n")]);
        let ours = tree(&[(file, "z\tCT\n0\t0.1\t\n1\t0.20004\t\n2\t0.3\t\n")]);
        assert_eq!(Comparison::of(&theirs, &theirs).verdict(&run), None);
        let differing = Comparison::of(&theirs, &ours);
        assert!(differing.verdict(&run).unwrap().contains("different"));
        run.deviation = Some("D-27".into());
        assert_eq!(differing.verdict(&run), None);
        let same = Comparison::of(&theirs, &theirs).verdict(&run).unwrap();
        assert!(
            same.contains("stated to differ by D-27, but the same"),
            "{same}"
        );
        // A field that is no number differs by 1.
        let (rows, all, largest) = rows_that_differ(&theirs[file], &ours[file]);
        assert_eq!((rows, all, largest), (2, 3, 1.0));
        let (_, _, largest) = rows_that_differ(&theirs[file][..18], &ours[file][..22]);
        assert!((largest - 0.00004).abs() < 1e-12, "{largest}");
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
            "report_general_stats_data": {"s": {"mean": 48.5}, "mapdamage": {"m": {}}},
            "report_saved_raw_data": {"multiqc_damageprofiler_metrics": {"s": {}, "t": {}}},
        });
        let mut b = a.clone();
        b["report_creation_date"] = "2026-12-19, 10:01 UTC".into();
        assert_eq!(differing_entries(&a, &b).unwrap(), (2, vec![]));
        assert_eq!(samples(&a), (2, 1));

        b["report_general_stats_data"]["s"]["mean"] = 48.500_000_000_000_01.into();
        assert_eq!(
            differing_entries(&a, &b).unwrap(),
            (2, vec!["report_general_stats_data".to_string()])
        );
        // An entry that only one side has is a difference.
        b["report_plot_data"] = serde_json::json!({});
        assert_eq!(differing_entries(&a, &b).unwrap().1.len(), 2);
        assert_eq!(samples(&serde_json::json!({})), (0, 0));
        assert!(differing_entries(&serde_json::json!([]), &a).is_err());
    }
}
