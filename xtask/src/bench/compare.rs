//! Compares what an original tool wrote with what its counterpart wrote, so
//! that no speed is reported for a command that did something else.
//!
//! Every comparison gives one number, 0 when both are the same, and the manifest
//! says for each command how large it may be (`allow`).

use std::collections::{BTreeMap, VecDeque};
use std::fs;
use std::io::{BufRead as _, BufReader, Lines};
use std::path::{Path, PathBuf};
use std::process::{Child, ChildStdout, Command, Stdio};

use anyhow::{Context, Result, bail, ensure};
use serde::{Deserialize, Serialize};

use super::{INPUT_ENVIRONMENT, Programs, Step};
use crate::golden;

/// What is compared, and what the number is.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub(super) enum Check {
    /// Every text and JSON file of DamageProfiler 1.1: files that differ.
    Damageprofiler,
    /// The two frequency files of DamageProfiler 0.4.9 without comments: files that differ.
    Damageprofiler049,
    /// The tables of mapDamage without comments: files that differ.
    Mapdamage,
    /// The table of `pmdtools --deamination`: largest difference of a frequency.
    Pmdtools,
    /// C>T at the 5' end and G>A at the 3' end: largest difference of a frequency.
    Frequencies,
    /// The reads of a BAM file without their tags: share that differs.
    Reads,
    /// The same without base qualities.
    ReadsWithoutQualities,
    /// Damage at the ends by a fitted model: largest difference.
    Fit,
    /// PMD scores by two models: 1 minus their correlation.
    Scores,
    /// The number of reads: share that is missing.
    Count,
}

/// A line of `comparisons.jsonl`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub(super) struct Comparison {
    pub(super) command: String,
    pub(super) input: String,
    pub(super) threads: u32,
    pub(super) difference: f64,
    pub(super) allowed: f64,
    pub(super) detail: String,
}

impl Comparison {
    pub(super) fn passes(&self) -> bool {
        self.difference <= self.allowed
    }

    pub(super) fn line(&self) -> String {
        let word = if self.passes() { "agrees" } else { "DIFFERS" };
        format!(
            "{word:<8} {} on {}: {}",
            self.command, self.input, self.detail
        )
    }
}

/// The folders of both commands, and the programs that read their files.
pub(super) struct Pair<'a> {
    pub(super) theirs: &'a Path,
    pub(super) ours: &'a Path,
    pub(super) programs: &'a Programs,
}

fn read(path: &Path) -> Result<String> {
    fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))
}

fn unpacked(path: &Path) -> Result<String> {
    let output = Command::new("/usr/bin/gzip")
        .arg("-dc")
        .arg(path)
        .output()?;
    ensure!(
        output.status.success(),
        "unpacking {} failed",
        path.display()
    );
    Ok(String::from_utf8_lossy(&output.stdout).into_owned())
}

fn number(text: &str) -> Result<f64> {
    text.trim()
        .parse()
        .with_context(|| format!("`{text}` is no number"))
}

impl Pair<'_> {
    pub(super) fn compare(&self, check: Check, tool: &str) -> Result<(f64, String)> {
        match check {
            Check::Damageprofiler => self.damageprofiler(),
            Check::Damageprofiler049 => self.tables(
                &["5pCtoT_freq.txt", "3pGtoA_freq.txt"],
                &self.theirs.join("out/reads"),
                &self.ours.join("out"),
            ),
            Check::Mapdamage => self.tables(
                &["misincorporation.txt", "dnacomp.txt", "lgdistribution.txt"],
                &self.theirs.join("out"),
                &self.ours.join("out/compat/mapdamage/results_reads"),
            ),
            Check::Pmdtools => pmdtools(
                &read(&self.theirs.join("out/deamination.txt"))?,
                &read(&self.ours.join("out/compat/pmdtools/deamination.txt"))?,
            ),
            Check::Frequencies => self.frequencies(tool),
            Check::Reads => self.reads(11),
            Check::ReadsWithoutQualities => self.reads(10),
            Check::Fit => self.fit(tool),
            Check::Scores => self.scores(),
            Check::Count => self.count(),
        }
    }

    fn damageprofiler(&self) -> Result<(f64, String)> {
        let files = |folder: &Path| -> Result<BTreeMap<String, Vec<u8>>> {
            Ok(golden::read_tree(folder)?
                .into_iter()
                .filter(|(name, _)| {
                    let end = Path::new(name).extension();
                    end.is_some_and(|e| e == "txt" || e == "json")
                })
                .collect())
        };
        let theirs = files(&self.theirs.join("out"))?;
        let ours = files(&self.ours.join("out"))?;
        ensure!(theirs.len() >= 10, "DamageProfiler wrote too few files");
        let differ: Vec<&String> = theirs
            .iter()
            .filter(|(name, bytes)| ours.get(*name) != Some(bytes))
            .map(|(name, _)| name)
            .collect();
        Ok(files_result(theirs.len(), &differ))
    }

    fn tables(&self, names: &[&str], theirs: &Path, ours: &Path) -> Result<(f64, String)> {
        let mut differ = Vec::new();
        for name in names {
            let a = rows(name, &read(&theirs.join(name))?);
            let b = rows(name, &read(&ours.join(name))?);
            ensure!(!a.is_empty(), "{name} of the original has no rows");
            if a != b {
                differ.push(*name);
            }
        }
        Ok(files_result(names.len(), &differ))
    }

    fn frequencies(&self, tool: &str) -> Result<(f64, String)> {
        let ours = our_frequencies(&read(&self.ours.join("out/frequencies.tsv"))?)?;
        let theirs = match tool {
            "bam2prof" => self.bam2prof()?,
            "pmdshodh" => pmdshodh(&read(&self.theirs.join("out/damage.json"))?)?,
            "metadmg" => {
                // One count for all reads has the number 0, as the first reference has.
                let all = ours.keys().all(|(stratum, _, _)| stratum == "all");
                self.metadmg(all)?
            }
            _ => bail!("no frequencies of {tool} are known"),
        };
        largest_difference(&theirs, &ours)
    }

    fn bam2prof(&self) -> Result<Frequencies> {
        let mut found = Frequencies::new();
        for entry in fs::read_dir(self.theirs.join("out/profile"))? {
            let path = entry?.path();
            let name = path.file_name().unwrap_or_default().to_string_lossy();
            // `reads_<reference>_n<reads>_5p.prof`, with `classic` for all.
            let (end, column) = match name.rsplit('_').next() {
                Some("5p.prof") => (End::Five, "C>T"),
                Some("3p.prof") => (End::Three, "G>A"),
                _ => continue,
            };
            let reference = name
                .strip_prefix("reads_")
                .and_then(|n| n.rsplitn(3, '_').nth(2))
                .with_context(|| format!("the name {name} is not known"))?;
            let stratum = if reference == "classic" {
                "all"
            } else {
                reference
            };
            let text = read(&path)?;
            let mut lines = text.lines();
            let column = position(lines.next().unwrap_or_default(), column)?;
            for (n, line) in lines.enumerate() {
                let value = number(line.split('\t').nth(column).unwrap_or_default())?;
                found.insert((stratum.to_owned(), end, n + 1), value);
            }
        }
        Ok(found)
    }

    fn metadmg(&self, all: bool) -> Result<Frequencies> {
        let names = if all { "" } else { " -bam reads.bam" };
        let line = format!("metaDMG-cpp print out/damage.bdamage.gz -howmany 25{names}");
        let output = self
            .programs
            .shell("metadmg", &line, self.theirs)
            .output()?;
        ensure!(output.status.success(), "metaDMG-cpp print failed");
        metadmg_table(&String::from_utf8_lossy(&output.stdout), all)
    }

    fn records(&self, folder: &Path) -> Result<Records> {
        let path = ["kept", "trimmed", "masked", "rescaled"]
            .iter()
            .map(|name| PathBuf::from(format!("out/{name}.bam")))
            .find(|path| folder.join(path).exists())
            .with_context(|| format!("{} has no reads", folder.display()))?;
        let line = format!("samtools view -@ 4 {}", path.display());
        let mut child = self
            .programs
            .shell(INPUT_ENVIRONMENT, &line, folder)
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .context("starting samtools")?;
        let lines = BufReader::with_capacity(1 << 20, child.stdout.take().context("no output")?);
        Ok(Records {
            child,
            lines: lines.lines(),
        })
    }

    fn reads(&self, fields: usize) -> Result<(f64, String)> {
        let mut theirs = self.records(self.theirs)?;
        let mut ours = self.records(self.ours)?;
        let found = compare_reads(&mut || theirs.next(fields), &mut || ours.next(fields))?;
        theirs.finish()?;
        ours.finish()?;
        Ok(found.result())
    }

    fn count(&self) -> Result<(f64, String)> {
        let mut theirs = self.records(self.theirs)?;
        let mut ours = self.records(self.ours)?;
        let found = compare_reads(&mut || theirs.next(11), &mut || ours.next(11))?;
        theirs.finish()?;
        ours.finish()?;
        #[allow(clippy::cast_precision_loss)]
        let missing = (found.only_theirs + found.only_ours) as f64 / found.theirs.max(1) as f64;
        Ok((missing, found.result().1))
    }

    fn scores(&self) -> Result<(f64, String)> {
        let open = |path: PathBuf| -> Result<Lines<BufReader<fs::File>>> {
            let file = fs::File::open(&path).with_context(|| format!("{}", path.display()))?;
            Ok(BufReader::with_capacity(1 << 20, file).lines())
        };
        let mut ours = open(self.ours.join("out/scores.tsv"))?;
        let header = ours.next().context("no scores")??;
        let (name, score) = (position(&header, "read")?, position(&header, "score")?);
        let mut theirs = open(self.theirs.join("out/scores.txt"))?;
        let mut sums = Correlation::default();
        for line in ours {
            let line = line?;
            let fields: Vec<&str> = line.split('\t').collect();
            let other = theirs.next().context("the original scored fewer reads")??;
            // `<name>\tPMD: <score>`
            let (read, value) = other.split_once('\t').context("a line without a tab")?;
            ensure!(read == fields[name], "the scores are not in the same order");
            if let Ok(a) = fields[score].parse::<f64>() {
                sums.add(a, number(value.trim_start_matches("PMD:"))?);
            }
        }
        ensure!(theirs.next().is_none(), "the original scored more reads");
        let r = sums.value();
        Ok((1.0 - r, format!("correlation {r:.3} over {} reads", sums.n)))
    }

    fn fit(&self, tool: &str) -> Result<(f64, String)> {
        match tool {
            "mapdamage" => {
                let table = read(&self.theirs.join("out/Stats_out_MCMC_iter_summ_stat.csv"))?;
                let ours = read(&self.ours.join("out/fit/posterior.tsv"))?;
                let ours = long_table(&ours, "mean")?;
                let header = table.lines().next().unwrap_or_default().replace('"', "");
                let mean = table
                    .lines()
                    .find(|l| l.starts_with("\"Mean\""))
                    .context("no means")?;
                let mut pairs = Vec::new();
                for (theirs, name) in [
                    ("DeltaD", "delta_d"),
                    ("DeltaS", "delta_s"),
                    ("Lambda", "lambda"),
                ] {
                    let column = header
                        .split(',')
                        .position(|c| c == theirs)
                        .with_context(|| format!("no column {theirs}"))?;
                    let value = number(mean.split(',').nth(column).unwrap_or_default())?;
                    pairs.push((name, value, ours[name]));
                }
                Ok(parameters(&pairs))
            }
            "ngsbriggs" => {
                let text = unpacked(&self.theirs.join("out/parameters.txt.gz"))?;
                let line = text
                    .lines()
                    .find(|l| l.starts_with("lambda:"))
                    .context("ngsBriggs gave no estimates")?;
                let value = |name: &str| -> Result<f64> {
                    let rest = line
                        .split_once(&format!("{name}: "))
                        .with_context(|| format!("no {name}"))?
                        .1;
                    number(rest.split(' ').next().unwrap_or_default())
                };
                let ours = long_table(&read(&self.ours.join("out/fit/fit.tsv"))?, "estimate")?;
                Ok(parameters(&[
                    ("delta_d", value("delta")?, ours["delta_d"]),
                    ("delta_s", value("delta_s")?, ours["delta_s"]),
                    ("lambda", value("lambda")?, ours["lambda"]),
                ]))
            }
            "metadmg" => {
                let table = unpacked(&self.theirs.join("out/fit.dfit.gz"))?;
                let theirs = column_by(&table, '\t', "taxid", "A")?;
                let theirs = theirs.values().next().copied().context("no fit")?;
                let ours = self.decay("amplitude")?;
                Ok(parameters(&[("amplitude", theirs, ours["all"])]))
            }
            "pydamage" => {
                let table = read(&self.theirs.join("out/pydamage/pydamage_results.csv"))?;
                let theirs = column_by(&table, ',', "reference", "damage_model_pmax")?;
                let reads = column_by(&table, ',', "reference", "nb_reads_aligned")?;
                // Its largest damage has the background in it.
                let (ours, background) = (self.decay("amplitude")?, self.decay("background")?);
                let mut pairs = Vec::new();
                for (reference, value) in &theirs {
                    let name = if reference == "reference" {
                        "all"
                    } else {
                        reference
                    };
                    if reads[reference] >= 1000.0 {
                        let ours = ours
                            .get(name)
                            .with_context(|| format!("no fit of {name}"))?;
                        pairs.push((name, *value, *ours + background[name]));
                    }
                }
                ensure!(!pairs.is_empty(), "no reference has 1,000 reads");
                Ok(parameters(&pairs))
            }
            _ => bail!("no fit of {tool} is known"),
        }
    }

    fn decay(&self, column: &str) -> Result<BTreeMap<String, f64>> {
        let table = read(&self.ours.join("out/fit/decay.tsv"))?;
        column_by(&table, '\t', "stratum", column)
    }
}

fn files_result<T: AsRef<str>>(all: usize, differ: &[T]) -> (f64, String) {
    #[allow(clippy::cast_precision_loss)]
    let number = differ.len() as f64;
    if differ.is_empty() {
        return (number, format!("{all} of {all} files are the same"));
    }
    let names: Vec<&str> = differ.iter().take(5).map(AsRef::as_ref).collect();
    (
        number,
        format!(
            "{} of {all} files differ: {}",
            differ.len(),
            names.join(", ")
        ),
    )
}

/// The rows of a table that count: no comments and no empty lines. The order of
/// the lengths is that of the first read of each in mapDamage (D-22).
fn rows(name: &str, text: &str) -> Vec<String> {
    let mut rows: Vec<String> = text
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
        .map(str::to_owned)
        .collect();
    if name == "lgdistribution.txt" {
        rows.sort();
    }
    rows
}

/// The tables of `--deamination`, number by number.
fn pmdtools(theirs: &str, ours: &str) -> Result<(f64, String)> {
    let (theirs, ours) = (rows("", theirs), rows("", ours));
    ensure!(
        theirs.len() == ours.len() && theirs.len() > 1 && theirs[0] == ours[0],
        "the tables of --deamination have other rows"
    );
    let mut largest = 0.0_f64;
    let mut differ = 0;
    for (a, b) in theirs.iter().zip(&ours).skip(1) {
        let (a, b): (Vec<&str>, Vec<&str>) = (a.split('\t').collect(), b.split('\t').collect());
        ensure!(
            a.len() == b.len() && a[0] == b[0],
            "a row is of another kind"
        );
        for (a, b) in a.iter().zip(&b).filter(|(a, b)| a != b) {
            largest = largest.max((number(a)? - number(b)?).abs());
            differ += 1;
        }
    }
    let detail = if differ == 0 {
        "every number is the same".to_owned()
    } else {
        format!("{differ} numbers differ, by at most {largest:.5}")
    };
    Ok((largest, detail))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum End {
    Five,
    Three,
}

/// Frequency of C>T at the 5' end or of G>A at the 3' end, by group and position from 1.
type Frequencies = BTreeMap<(String, End, usize), f64>;

fn position(header: &str, column: &str) -> Result<usize> {
    header
        .split('\t')
        .position(|c| c == column)
        .with_context(|| format!("there is no column `{column}`"))
}

fn our_frequencies(text: &str) -> Result<Frequencies> {
    let mut lines = text.lines();
    let header = lines.next().unwrap_or_default();
    let (stratum, end, place) = (
        position(header, "stratum")?,
        position(header, "end")?,
        position(header, "position")?,
    );
    let (ct, ga) = (position(header, "C>T")?, position(header, "G>A")?);
    let mut found = Frequencies::new();
    for line in lines {
        let fields: Vec<&str> = line.split('\t').collect();
        let (end, column) = match fields[end] {
            "5p" => (End::Five, ct),
            _ => (End::Three, ga),
        };
        // `NA` where no such base is.
        if let Ok(value) = fields[column].parse() {
            found.insert(
                (fields[stratum].to_owned(), end, fields[place].parse()?),
                value,
            );
        }
    }
    Ok(found)
}

fn pmdshodh(text: &str) -> Result<Frequencies> {
    let json: serde_json::Value = serde_json::from_str(text)?;
    let mut found = Frequencies::new();
    for (end, key, from, to) in [
        (End::Five, "five_prime", "C", "T"),
        (End::Three, "three_prime", "G", "A"),
    ] {
        let counts = |base: &str| -> Result<Vec<f64>> {
            json["damage"][key][from][base]
                .as_array()
                .with_context(|| format!("no counts of {from}>{base}"))?
                .iter()
                .map(|n| n.as_f64().context("no number"))
                .collect()
        };
        let bases = [counts("A")?, counts("C")?, counts("G")?, counts("T")?];
        let changed = counts(to)?;
        for (n, changed) in changed.iter().enumerate() {
            let all: f64 = bases.iter().map(|b| b[n]).sum();
            if all > 0.0 {
                found.insert(("all".to_owned(), end, n + 1), changed / all);
            }
        }
    }
    Ok(found)
}

fn metadmg_table(text: &str, all: bool) -> Result<Frequencies> {
    let mut lines = text.lines();
    let header = lines.next().unwrap_or_default();
    let (ct, ga) = (position(header, "CT")?, position(header, "GA")?);
    let mut found = Frequencies::new();
    for line in lines {
        let fields: Vec<&str> = line.split('\t').collect();
        let (end, column) = if fields[2].starts_with('5') {
            (End::Five, ct)
        } else {
            (End::Three, ga)
        };
        let stratum = if all { "all" } else { fields[0] };
        let place: usize = fields[3].parse()?;
        found.insert(
            (stratum.to_owned(), end, place + 1),
            number(fields[column])?,
        );
    }
    Ok(found)
}

fn largest_difference(theirs: &Frequencies, ours: &Frequencies) -> Result<(f64, String)> {
    let mut largest = (0.0, String::new());
    let mut compared = 0;
    for ((stratum, end, place), a) in theirs {
        let Some(b) = ours.get(&(stratum.clone(), *end, *place)) else {
            continue;
        };
        compared += 1;
        if (a - b).abs() > largest.0 {
            let end = if *end == End::Five { "5'" } else { "3'" };
            largest = (
                (a - b).abs(),
                format!(" ({a:.4} against {b:.4} at {end} position {place} of {stratum})"),
            );
        }
    }
    ensure!(
        compared >= 20,
        "only {compared} frequencies are in both outputs"
    );
    let detail = format!(
        "{compared} frequencies, largest difference {:.5}{}",
        largest.0, largest.1
    );
    Ok((largest.0, detail))
}

/// Records of `samtools view`.
struct Records {
    child: Child,
    lines: Lines<BufReader<ChildStdout>>,
}

impl Records {
    /// The first `fields` columns of the next record.
    fn next(&mut self, fields: usize) -> Result<Option<String>> {
        let Some(line) = self.lines.next() else {
            return Ok(None);
        };
        let mut line = line?;
        if let Some((end, _)) = line.match_indices('\t').nth(fields - 1) {
            line.truncate(end);
        }
        Ok(Some(line))
    }

    fn finish(mut self) -> Result<()> {
        ensure!(self.child.wait()?.success(), "samtools view failed");
        Ok(())
    }
}

#[derive(Debug, Default, PartialEq)]
struct ReadsFound {
    theirs: u64,
    ours: u64,
    /// The same read with something else in it.
    changed: u64,
    only_theirs: u64,
    only_ours: u64,
}

impl ReadsFound {
    fn result(&self) -> (f64, String) {
        let differ = self.changed + self.only_theirs + self.only_ours;
        #[allow(clippy::cast_precision_loss)]
        let share = differ as f64 / self.theirs.max(self.ours).max(1) as f64;
        let detail = if differ == 0 {
            format!("all {} reads are the same", self.theirs)
        } else {
            format!(
                "of {} reads {} differ, {} are only in the original's output and {} only in ours",
                self.theirs, self.changed, self.only_theirs, self.only_ours
            )
        };
        (share, detail)
    }
}

/// Which read a record is: name, flag, sequence and position. Masking changes
/// only the bases, so they are left out.
fn key(record: &str) -> (&str, &str, &str, &str) {
    let mut fields = record.split('\t');
    let mut next = || fields.next().unwrap_or_default();
    (next(), next(), next(), next())
}

/// Lines up two files that hold reads in the same order, each perhaps without
/// some of them.
fn compare_reads(
    theirs: &mut dyn FnMut() -> Result<Option<String>>,
    ours: &mut dyn FnMut() -> Result<Option<String>>,
) -> Result<ReadsFound> {
    /// How far apart the same read is looked for.
    const AHEAD: usize = 2000;
    let mut found = ReadsFound::default();
    let (mut a, mut b): (VecDeque<String>, VecDeque<String>) = Default::default();
    let mut fill = |a: &mut VecDeque<String>,
                    b: &mut VecDeque<String>,
                    size: usize,
                    found: &mut ReadsFound|
     -> Result<()> {
        while a.len() < size
            && let Some(record) = theirs()?
        {
            found.theirs += 1;
            a.push_back(record);
        }
        while b.len() < size
            && let Some(record) = ours()?
        {
            found.ours += 1;
            b.push_back(record);
        }
        Ok(())
    };
    loop {
        fill(&mut a, &mut b, 1, &mut found)?;
        let (Some(x), Some(y)) = (a.front(), b.front()) else {
            break;
        };
        if key(x) == key(y) {
            found.changed += u64::from(x != y);
            a.pop_front();
            b.pop_front();
            continue;
        }
        fill(&mut a, &mut b, AHEAD, &mut found)?;
        let skip_theirs = a.iter().position(|r| key(r) == key(&b[0]));
        let skip_ours = b.iter().position(|r| key(r) == key(&a[0]));
        match (skip_theirs, skip_ours) {
            (Some(n), None) => {
                found.only_theirs += n as u64;
                a.drain(..n);
            }
            (None, Some(n)) => {
                found.only_ours += n as u64;
                b.drain(..n);
            }
            (Some(n), Some(m)) if n <= m => {
                found.only_theirs += n as u64;
                a.drain(..n);
            }
            (Some(_), Some(m)) => {
                found.only_ours += m as u64;
                b.drain(..m);
            }
            (None, None) => {
                found.only_theirs += 1;
                found.only_ours += 1;
                a.pop_front();
                b.pop_front();
            }
        }
    }
    // One of them is at its end; what the other still has is only there.
    found.only_theirs += a.len() as u64;
    found.only_ours += b.len() as u64;
    while theirs()?.is_some() {
        found.theirs += 1;
        found.only_theirs += 1;
    }
    while ours()?.is_some() {
        found.ours += 1;
        found.only_ours += 1;
    }
    Ok(found)
}

#[derive(Default)]
struct Correlation {
    n: u64,
    mean: (f64, f64),
    squares: (f64, f64),
    products: f64,
}

impl Correlation {
    #[allow(clippy::cast_precision_loss)]
    fn add(&mut self, a: f64, b: f64) {
        self.n += 1;
        let (da, db) = (a - self.mean.0, b - self.mean.1);
        self.mean.0 += da / self.n as f64;
        self.mean.1 += db / self.n as f64;
        self.squares.0 += da * (a - self.mean.0);
        self.squares.1 += db * (b - self.mean.1);
        self.products += da * (b - self.mean.1);
    }

    fn value(&self) -> f64 {
        self.products / (self.squares.0 * self.squares.1).sqrt()
    }
}

/// The rows of all reads of a table with a row for each `parameter`.
fn long_table(text: &str, value: &str) -> Result<BTreeMap<String, f64>> {
    let mut lines = text.lines();
    let header = lines.next().unwrap_or_default();
    let (stratum, parameter, value) = (
        position(header, "stratum")?,
        position(header, "parameter")?,
        position(header, value)?,
    );
    let mut found = BTreeMap::new();
    for line in lines {
        let fields: Vec<&str> = line.split('\t').collect();
        if fields[stratum] == "all" {
            found.insert(fields[parameter].to_owned(), number(fields[value])?);
        }
    }
    for name in ["delta_d", "delta_s", "lambda"] {
        ensure!(found.contains_key(name), "there is no {name}");
    }
    Ok(found)
}

/// One column of a table by another. Values that are no numbers are left out.
fn column_by(text: &str, separator: char, by: &str, value: &str) -> Result<BTreeMap<String, f64>> {
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap_or_default().split(separator).collect();
    let find = |name: &str| {
        header
            .iter()
            .position(|c| *c == name)
            .with_context(|| format!("there is no column `{name}`"))
    };
    let (by, value) = (find(by)?, find(value)?);
    Ok(lines
        .filter_map(|line| {
            let fields: Vec<&str> = line.split(separator).collect();
            Some((
                (*fields.get(by)?).to_owned(),
                fields.get(value)?.parse().ok()?,
            ))
        })
        .collect())
}

/// Parameters of two fits. `lambda` says how long overhangs are and no
/// frequency, so it is shown and does not count.
fn parameters(pairs: &[(&str, f64, f64)]) -> (f64, String) {
    let largest = pairs
        .iter()
        .filter(|(name, _, _)| *name != "lambda")
        .map(|(_, a, b)| (a - b).abs())
        .fold(0.0, f64::max);
    let shown: Vec<String> = pairs
        .iter()
        .take(4)
        .map(|(name, a, b)| format!("{name} {a:.4} against {b:.4}"))
        .collect();
    let more = pairs.len().saturating_sub(4);
    let more = if more > 0 {
        format!(", and {more} more")
    } else {
        String::new()
    };
    (largest, shown.join(", ") + &more)
}

/// Compares a command with its counterpart. A comparison that cannot be made,
/// for a file that is not there or not readable, is an error.
pub(super) fn compare(
    programs: &Programs,
    command: &Step,
    (theirs, ours): (&Path, &Path),
    input: &str,
    threads: u32,
) -> Result<Comparison> {
    let check = command.check.context("there is nothing to compare")?;
    let pair = Pair {
        theirs,
        ours,
        programs,
    };
    let (difference, detail) = pair
        .compare(check, &command.tool)
        .with_context(|| format!("comparing {} on {input}", command.id))?;
    Ok(Comparison {
        command: command.id.clone(),
        input: input.to_owned(),
        threads,
        difference,
        allowed: command.allow,
        detail,
    })
}

const FILE: &str = "benchmarks/results/comparisons.jsonl";

/// Replaces what is known of the same command, input and threads.
pub(super) fn keep(root: &Path, new: Comparison) -> Result<()> {
    let mut all = load(root)?;
    all.retain(|c| (&c.command, &c.input, c.threads) != (&new.command, &new.input, new.threads));
    all.push(new);
    all.sort_by(|a, b| (&a.command, &a.input, a.threads).cmp(&(&b.command, &b.input, b.threads)));
    let mut text = String::new();
    for one in &all {
        text += &serde_json::to_string(one)?;
        text.push('\n');
    }
    fs::write(root.join(FILE), text)?;
    Ok(())
}

pub(super) fn load(root: &Path) -> Result<Vec<Comparison>> {
    let path = root.join(FILE);
    if !path.exists() {
        return Ok(Vec::new());
    }
    fs::read_to_string(path)?
        .lines()
        .map(|line| serde_json::from_str(line).with_context(|| format!("reading {FILE}")))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lined_up(theirs: &[&str], ours: &[&str]) -> ReadsFound {
        let iterate = |reads: &[&str]| {
            let mut reads: VecDeque<String> = reads.iter().map(|r| (*r).to_owned()).collect();
            move || Ok(reads.pop_front())
        };
        compare_reads(&mut iterate(theirs), &mut iterate(ours)).unwrap()
    }

    #[test]
    fn reads_are_lined_up() {
        let (a, b, c, d) = (
            "a\t0\t1\t5\tx",
            "b\t0\t1\t6\tx",
            "c\t0\t1\t7\tx",
            "d\t0\t1\t8\tx",
        );
        let found = lined_up(&[a, b, c], &[a, b, c]);
        assert_eq!(found.result(), (0.0, "all 3 reads are the same".to_owned()));
        let found = lined_up(&[a, b, c, d], &[a, "b\t0\t1\t6\ty", d]);
        assert_eq!(
            (found.changed, found.only_theirs, found.only_ours),
            (1, 1, 0)
        );
        assert!((found.result().0 - 0.5).abs() < 1e-12);
        let found = lined_up(&[b], &[a, b, c, d]);
        assert_eq!(
            (found.changed, found.only_theirs, found.only_ours),
            (0, 0, 3)
        );
        assert_eq!((found.theirs, found.ours), (1, 4));
        let found = lined_up(&[a, b], &[c, d]);
        assert_eq!((found.only_theirs, found.only_ours), (2, 2));
        let found = lined_up(&[a, a, b], &[a, b]);
        assert_eq!(
            (found.changed, found.only_theirs, found.only_ours),
            (0, 1, 0)
        );
        let found = lined_up(&[a, b], &[a, "x\t0\t1\t5\tx", "y\t0\t1\t5\tx"]);
        assert_eq!((found.only_theirs, found.only_ours), (1, 2));
        assert!((found.result().0 - 1.0).abs() < 1e-12);
        let found = lined_up(&[a, b, c, d], &[a]);
        assert_eq!(
            (found.changed, found.only_theirs, found.only_ours),
            (0, 3, 0)
        );
        assert_eq!(found.theirs, 4);
        // Crossed: the nearer one is taken.
        let found = lined_up(&[a, c, d, b], &[b, a, c, d]);
        assert_eq!(
            (found.changed, found.only_theirs, found.only_ours),
            (0, 1, 1)
        );
        // The same name on the other strand is another read.
        let found = lined_up(&[a], &["a\t16\t1\t5\tx"]);
        assert_eq!(
            (found.changed, found.only_theirs, found.only_ours),
            (0, 1, 1)
        );
    }

    #[test]
    fn frequencies_of_each_tool_are_read() {
        let ours = our_frequencies(
            "stratum\tend\tposition\tC>T\tG>A\nall\t5p\t1\t0.2\t0.01\nall\t3p\t2\t0.02\t0.3\nall\t3p\t3\t0.02\tNA\n",
        )
        .unwrap();
        assert_eq!(ours.len(), 2);
        assert_eq!(ours[&("all".into(), End::Five, 1)], 0.2);
        assert_eq!(ours[&("all".into(), End::Three, 2)], 0.3);
        let table = "taxid\tNalignments\tDirection\tPos\tCT\tGA\n0\t9\t5'\t0\t0.25\t0.1\n0\t9\t3'\t1\t0.1\t0.5\n";
        let theirs = metadmg_table(table, true).unwrap();
        assert_eq!(theirs[&("all".into(), End::Five, 1)], 0.25);
        assert_eq!(theirs[&("all".into(), End::Three, 2)], 0.5);
        let theirs = metadmg_table(table, false).unwrap();
        assert_eq!(theirs[&("0".into(), End::Three, 2)], 0.5);
        let theirs = pmdshodh(
            r#"{"damage":{"five_prime":{"C":{"A":[1],"C":[6],"G":[0],"T":[3]}},
                "three_prime":{"G":{"A":[1,0],"C":[0,0],"G":[1,0],"T":[0,0]}}}}"#,
        )
        .unwrap();
        assert_eq!(theirs.len(), 2);
        assert_eq!(theirs[&("all".into(), End::Five, 1)], 0.3);
        assert_eq!(theirs[&("all".into(), End::Three, 1)], 0.5);
        // Too little in common to say anything.
        assert!(largest_difference(&theirs, &ours).is_err());
        let many: Frequencies = (1..=25)
            .map(|n| (("all".to_owned(), End::Five, n), 0.1))
            .collect();
        let mut other = many.clone();
        other.insert(("all".into(), End::Five, 7), 0.15);
        assert_eq!(largest_difference(&many, &many).unwrap().0, 0.0);
        let (difference, detail) = largest_difference(&many, &other).unwrap();
        assert!((difference - 0.05).abs() < 1e-12);
        assert!(detail.contains("5' position 7 of all"), "{detail}");
    }

    /// Files of both sides, in folders of their own.
    fn compared(check: Check, files: &[(&str, &str, &str)]) -> Result<(f64, String)> {
        static NUMBER: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let number = NUMBER.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let root =
            std::env::temp_dir().join(format!("xtask-compare-{}-{number}", std::process::id()));
        for (side, name, text) in files {
            let path = root.join(side).join("out").join(name);
            fs::create_dir_all(path.parent().unwrap()).unwrap();
            fs::write(path, text).unwrap();
        }
        let found = Pair {
            theirs: &root.join("theirs"),
            ours: &root.join("ours"),
            programs: &Programs {
                variables: BTreeMap::new(),
            },
        }
        .compare(check, "x");
        fs::remove_dir_all(root).unwrap();
        found
    }

    #[test]
    fn files_that_differ_are_found() {
        let names: Vec<String> = (0..10).map(|n| format!("chr1/{n}.txt")).collect();
        let mut files: Vec<(&str, &str, &str)> = Vec::new();
        for name in &names {
            files.push(("theirs", name, "a"));
            files.push(("ours", name, "a"));
        }
        files.push(("theirs", "plot.pdf", "a"));
        assert_eq!(compared(Check::Damageprofiler, &files).unwrap().0, 0.0);
        files[1].2 = "b";
        let (number, detail) = compared(Check::Damageprofiler, &files).unwrap();
        assert_eq!(number, 1.0);
        assert_eq!(detail, "1 of 10 files differ: chr1/0.txt");
        // One that is not there.
        files.remove(3);
        assert_eq!(compared(Check::Damageprofiler, &files).unwrap().0, 2.0);
        assert!(compared(Check::Damageprofiler, &files[..4]).is_err());

        let ours = "compat/pmdtools/deamination.txt";
        let mut files = [
            ("theirs", "deamination.txt", "z\tCT\n0\t0.1\t\n\n"),
            ("ours", ours, "z\tCT\n0\t0.1\t\n"),
        ];
        assert_eq!(compared(Check::Pmdtools, &files).unwrap().0, 0.0);
        files[1].2 = "z\tCT\n0\t0.3\t\n";
        let (number, detail) = compared(Check::Pmdtools, &files).unwrap();
        assert!((number - 0.2).abs() < 1e-12);
        assert_eq!(detail, "1 numbers differ, by at most 0.20000");
        for other in ["z\tCT\n1\t0.1\t\n", "z\tCT\n", "z\tCA\n0\t0.1\t\n", ""] {
            files[1].2 = other;
            assert!(compared(Check::Pmdtools, &files).is_err(), "{other}");
        }
    }

    #[test]
    fn scores_belong_to_the_same_reads() {
        let ours = "read\tflag\tscore\na\t0\t1.0\nb\t0\tNA\nc\t0\t3.0\nd\t0\t2.0\n";
        let with = |theirs: &str| {
            compared(
                Check::Scores,
                &[
                    ("ours", "scores.tsv", ours),
                    ("theirs", "scores.txt", theirs),
                ],
            )
        };
        let all = "a\tPMD: 2\nb\tPMD: 0\nc\tPMD: 6\nd\tPMD: 4\n";
        assert!(with(all).unwrap().0.abs() < 1e-12);
        assert!(with(&all.replace("c\t", "e\t")).is_err());
        assert!(with(&(all.to_owned() + "f\tPMD: 1\n")).is_err());
        assert!(with(&all.replace("d\tPMD: 4\n", "")).is_err());
    }

    #[test]
    fn a_comparison_is_kept_once() {
        let root = std::env::temp_dir().join(format!("xtask-kept-{}", std::process::id()));
        fs::create_dir_all(root.join("benchmarks/results")).unwrap();
        let one = |command: &str, threads, difference| Comparison {
            command: command.into(),
            input: "i".into(),
            threads,
            difference,
            allowed: 0.5,
            detail: "x".into(),
        };
        assert!(one("a", 1, 0.5).passes() && !one("a", 1, 0.6).passes());
        assert!(one("a", 1, 0.6).line().starts_with("DIFFERS"));
        assert!(!one("a", 1, f64::NAN).passes());
        for new in [
            one("b", 1, 0.1),
            one("a", 4, 0.2),
            one("a", 1, 0.3),
            one("b", 1, 0.4),
        ] {
            keep(&root, new).unwrap();
        }
        assert_eq!(
            load(&root).unwrap(),
            [one("a", 1, 0.3), one("a", 4, 0.2), one("b", 1, 0.4)]
        );
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn a_correlation_is_one_for_a_line() {
        let mut same = Correlation::default();
        let mut opposite = Correlation::default();
        for n in 0..10 {
            same.add(f64::from(n), f64::from(n) * 3.0 + 1.0);
            opposite.add(f64::from(n), -f64::from(n));
        }
        assert!((same.value() - 1.0).abs() < 1e-12);
        assert!((opposite.value() + 1.0).abs() < 1e-12);
    }

    #[test]
    fn tables_are_compared_without_comments() {
        assert_eq!(rows("dnacomp.txt", "# a\nb\n\na\n"), ["b", "a"]);
        assert_eq!(rows("lgdistribution.txt", "# a\nb\n\na\n"), ["a", "b"]);
        assert_eq!(files_result::<&str>(3, &[]).0, 0.0);
        let (n, text) = files_result(3, &["x"]);
        assert_eq!((n, text.as_str()), (1.0, "1 of 3 files differ: x"));
    }

    #[test]
    fn parameters_are_compared() {
        let (difference, text) = parameters(&[("delta_s", 0.3, 0.25), ("lambda", 0.9, 0.1)]);
        assert!((difference - 0.05).abs() < 1e-12);
        assert_eq!(
            text,
            "delta_s 0.3000 against 0.2500, lambda 0.9000 against 0.1000"
        );
        let table = column_by("a,b\nx,1.5\ny,\nz,2\n", ',', "a", "b").unwrap();
        assert_eq!(table.len(), 2);
        assert_eq!(table["z"], 2.0);
    }
}
