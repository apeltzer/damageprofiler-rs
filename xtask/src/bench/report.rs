//! `cargo xtask bench report`: fills the tables of `docs/benchmarks.md` and
//! draws its charts from `benchmarks/results`. The text between the tables is
//! written by hand.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use anyhow::{Context, Result, ensure};
use libm::log10;

use super::compare::{self, Comparison};
use super::inputs::{self, Described, grouped};
use super::measure::{self, Machine, Measurement, Run, Status, median};
use super::{Manifest, OURS, Step, load};
use crate::golden;

const PAGE: &str = "docs/benchmarks.md";
const IMAGES: &str = "docs/images/benchmarks";

/// Everything the report is made of.
struct Results {
    manifest: Manifest,
    machine: Machine,
    inputs: BTreeMap<String, Described>,
    measurements: Vec<Measurement>,
    comparisons: Vec<Comparison>,
}

impl Results {
    fn read(root: &Path) -> Result<Self> {
        let machine = fs::read_to_string(root.join("benchmarks/results/machine.json"))
            .context("there are no results: run `cargo xtask bench run` first")?;
        Ok(Self {
            manifest: load(root)?,
            machine: serde_json::from_str(&machine)?,
            inputs: inputs::described(root)?,
            measurements: measure::measurements(root)?,
            comparisons: compare::load(root)?,
        })
    }

    fn measurement(&self, command: &str, input: &str, threads: u32) -> Option<&Measurement> {
        self.measurements
            .iter()
            .find(|m| m.command == command && m.input == input && m.threads == threads)
    }

    fn tool(&self, id: &str) -> String {
        let tool = &self.manifest.tools[id];
        if id == OURS {
            tool.name.clone()
        } else {
            format!("{} {}", tool.name, tool.version)
        }
    }

    /// What the outputs of an original are worth: `Err` says why its time is not shown.
    fn agrees(&self, command: &Step, input: &str, threads: u32) -> Result<&Comparison, String> {
        let found = self
            .comparisons
            .iter()
            .find(|c| c.command == command.id && c.input == input && c.threads == threads)
            .ok_or_else(|| "output not compared".to_owned())?;
        if found.passes() {
            Ok(found)
        } else {
            Err(format!("output differs: {}", found.detail))
        }
    }

    /// Wall time of a run that succeeded and, for an original, whose output agrees.
    fn wall(&self, command: &Step, input: &str, threads: u32) -> Option<f64> {
        let m = self.measurement(&command.id, input, threads)?;
        if command.tool != OURS {
            self.agrees(command, input, threads).ok()?;
        }
        (m.status == Status::Ok).then(|| wall(&m.runs))?
    }
}

fn wall(runs: &[Run]) -> Option<f64> {
    median(runs.iter().map(|r| r.wall_s).collect())
}

fn cpu(runs: &[Run]) -> Option<f64> {
    median(runs.iter().map(|r| r.cpu_s).collect())
}

fn peak(runs: &[Run]) -> u64 {
    runs.iter().map(|r| r.peak_bytes).max().unwrap_or(0)
}

/// Three digits that count, in the unit that suits.
fn time(seconds: f64) -> String {
    match seconds {
        s if s < 1.0 => format!("{:.0} ms", s * 1000.0),
        s if s < 10.0 => format!("{s:.2} s"),
        s if s < 100.0 => format!("{s:.1} s"),
        s if s < 6000.0 => format!("{:.1} min", s / 60.0),
        s => format!("{:.1} h", s / 3600.0),
    }
}

#[allow(clippy::cast_precision_loss)]
fn memory(bytes: u64) -> String {
    let mib = bytes as f64 / f64::from(1 << 20);
    if mib < 10.0 {
        format!("{mib:.1} MiB")
    } else if mib < 1024.0 {
        format!("{mib:.0} MiB")
    } else {
        format!("{:.1} GiB", mib / 1024.0)
    }
}

fn times(ratio: f64) -> String {
    if ratio < 10.0 {
        format!("{ratio:.1}×")
    } else {
        format!("{ratio:.0}×")
    }
}

/// The table of one task on one input, single-threaded.
fn task_table(results: &Results, task: &str, input: &str) -> String {
    let mut text = "| Command | Tool | Wall time | Slowest and fastest run | Processor time | Peak memory | Preparation | Time against ours | With preparation |\n\
        | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |\n"
        .to_owned();
    let mut notes = String::new();
    for command in results.manifest.command.iter().filter(|c| c.task == task) {
        let Some(m) = results.measurement(&command.id, input, 1) else {
            continue;
        };
        let tool = results.tool(&command.tool);
        let id = &command.id;
        let problem = if m.status == Status::Ok && command.tool != OURS {
            results.agrees(command, input, 1).err()
        } else {
            None
        };
        let (Some(seconds), Some(processor), None) = (wall(&m.runs), cpu(&m.runs), &problem) else {
            let why = problem
                .or_else(|| m.message.clone())
                .unwrap_or_else(|| "failed".to_owned());
            let why = why.replace('|', "/");
            let _ = writeln!(text, "| `{id}` | {tool} | {why} | | | | | | |");
            continue;
        };
        let (least, most) = m.runs.iter().fold((f64::MAX, 0.0_f64), |(a, b), r| {
            (a.min(r.wall_s), b.max(r.wall_s))
        });
        let spread = if m.runs.len() > 1 {
            format!("{} to {}", time(least), time(most))
        } else {
            "one run".to_owned()
        };
        let before = wall(&m.prepare_runs);
        let ours = command
            .counterpart
            .as_ref()
            .and_then(|id| results.measurement(id, input, 1))
            .and_then(|m| wall(&m.runs));
        let ratio = |s: f64| ours.map(|o| times(s / o)).unwrap_or_default();
        let _ = writeln!(
            text,
            "| `{id}` | {tool} | {} | {spread} | {} | {} | {} | {} | {} |",
            time(seconds),
            time(processor),
            memory(peak(&m.runs)),
            before.map(time).unwrap_or_default(),
            ratio(seconds),
            before.map(|b| ratio(b + seconds)).unwrap_or_default(),
        );
        for line in &command.differs {
            let _ = writeln!(notes, "- `{id}`: {line}.");
        }
    }
    if !notes.is_empty() {
        let _ = write!(text, "\nWhat could not be matched:\n\n{notes}");
    }
    text
}

fn tasks(results: &Results) -> String {
    let mut text = String::new();
    for (id, task) in &results.manifest.tasks {
        let _ = write!(text, "\n### {id}: {}\n", task.title);
        for input in &task.inputs {
            let there = results
                .measurements
                .iter()
                .any(|m| m.threads == 1 && &m.input == input && m.command.starts_with(&start(id)));
            if !there {
                continue;
            }
            let _ = write!(text, "\n#### `{input}`");
            if let Some(found) = results.inputs.get(input) {
                let _ = write!(text, ", {} reads", grouped(found.reads));
            }
            text += "\n\n";
            let _ = writeln!(text, "{}", task_table(results, id, input));
        }
    }
    text
}

fn start(task: &str) -> String {
    format!("{}-", task.to_lowercase())
}

/// How many times faster we are than each original: the range over the inputs.
fn summary(results: &Results) -> String {
    let mut text =
        "| Task | Against | Inputs | Faster by | Memory of the original | Our memory |\n\
        | --- | --- | ---: | ---: | ---: | ---: |\n"
            .to_owned();
    for command in results.manifest.command.iter().filter(|c| c.tool != OURS) {
        let Some(counterpart) = results
            .manifest
            .command
            .iter()
            .find(|c| Some(&c.id) == command.counterpart.as_ref())
        else {
            continue;
        };
        let mut ratios = Vec::new();
        let (mut theirs, mut ours) = (0, 0);
        for input in &results.manifest.tasks[&command.task].inputs {
            if let (Some(a), Some(b)) = (
                results.wall(command, input, 1),
                results.wall(counterpart, input, 1),
            ) {
                ratios.push(a / b);
                let of = |c: &Step| {
                    results
                        .measurement(&c.id, input, 1)
                        .map_or(0, |m| peak(&m.runs))
                };
                theirs = theirs.max(of(command));
                ours = ours.max(of(counterpart));
            }
        }
        if ratios.is_empty() {
            continue;
        }
        ratios.sort_by(f64::total_cmp);
        let range = match ratios.as_slice() {
            [one] => times(*one),
            [first, .., last] => format!("{} to {}", times(*first), times(*last)),
            [] => String::new(),
        };
        let _ = writeln!(
            text,
            "| {} | {} (`{}`) | {} | {range} | {} | {} |",
            command.task,
            results.tool(&command.tool),
            command.id,
            ratios.len(),
            memory(theirs),
            memory(ours),
        );
    }
    text
}

fn compared(results: &Results) -> String {
    let mut text =
        "| Command | Input | Threads | Has to be the same | Allowed difference | Found |\n\
        | --- | --- | ---: | --- | ---: | --- |\n"
            .to_owned();
    for found in &results.comparisons {
        let same = results
            .manifest
            .command
            .iter()
            .find(|c| c.id == found.command)
            .and_then(|c| c.same.as_deref())
            .unwrap_or_default();
        let _ = writeln!(
            text,
            "| `{}` | `{}` | {} | {same} | {} | {} |",
            found.command, found.input, found.threads, found.allowed, found.detail
        );
    }
    text
}

fn machine_table(m: &Machine) -> String {
    let mut text = "| | |\n| --- | --- |\n".to_owned();
    for (name, value) in [
        ("Machine", format!("{}, {}", m.model, m.processor)),
        (
            "Cores",
            format!(
                "{} performance, {} efficiency",
                m.performance_cores, m.efficiency_cores
            ),
        ),
        ("Memory", format!("{} GiB", m.memory_bytes >> 30)),
        ("Storage", m.storage.clone()),
        ("System", format!("{}, {}", m.system, m.kernel)),
        ("Timed with", m.hyperfine.clone()),
        (
            "Our program built with",
            format!("{}, release build", m.rustc),
        ),
    ] {
        let _ = writeln!(text, "| {name} | {value} |");
    }
    text
}

fn commands(results: &Results) -> String {
    let mut text = String::new();
    for command in &results.manifest.command {
        let _ = write!(
            text,
            "\n`{}`, {}:\n\n```sh\n",
            command.id,
            results.tool(&command.tool)
        );
        for (word, lines) in [("given", &command.given), ("preparation", &command.prepare)] {
            for line in lines {
                let _ = writeln!(text, "{line}  # {word}");
            }
        }
        for line in &command.run {
            let _ = writeln!(text, "{line}");
        }
        text += "```\n";
    }
    text
}

/// The paper's Table S1 next to ours: ratios only, its machine was another.
fn paper(results: &Results) -> String {
    /// Input, seconds of mapDamage and of DamageProfiler in the paper.
    const PAPER: [(&str, f64, f64); 4] = [
        ("tu7", 3.3, 2.0),
        ("jk2134", 4.2, 2.1),
        ("jorgen533", 28.3, 6.1),
        // All 94.8 million reads there, 1 million here.
        ("motala12-1m", 7603.6, 803.7),
    ];
    let mut text = "| Input | mapDamage against DamageProfiler, in the paper | Here | mapDamage against `profile` | DamageProfiler against `legacy` |\n\
        | --- | ---: | ---: | ---: | ---: |\n"
        .to_owned();
    let of = |id: &str, input: &str| {
        let command = results.manifest.command.iter().find(|c| c.id == id)?;
        results.wall(command, input, 1)
    };
    for (input, mapdamage, damageprofiler) in PAPER {
        let ratio = |a: &str, b: &str| match (of(a, input), of(b, input)) {
            (Some(a), Some(b)) => times(a / b),
            _ => "not timed".to_owned(),
        };
        let _ = writeln!(
            text,
            "| `{input}` | {} | {} | {} | {} |",
            times(mapdamage / damageprofiler),
            ratio("t2-mapdamage", "t2-damageprofiler"),
            ratio("t2-mapdamage", "t2-profile"),
            ratio("t2-damageprofiler", "t2-legacy"),
        );
    }
    text
}

/// Wall time by number of threads.
fn threads(results: &Results, input: &str) -> String {
    let series = &results.manifest.settings.thread_series;
    let mut text = "| Command | Tool |".to_owned();
    for n in series {
        let _ = write!(text, " {n} |");
    }
    text += " Speed-up |\n| --- | --- |";
    text += &" ---: |".repeat(series.len() + 1);
    text.push('\n');
    for command in &results.manifest.command {
        let found: Vec<Option<f64>> = series
            .iter()
            .map(|n| {
                let m = results.measurement(&command.id, input, *n)?;
                (m.status == Status::Ok).then(|| wall(&m.runs))?
            })
            .collect();
        if found.iter().flatten().count() < 2 {
            continue;
        }
        let _ = write!(
            text,
            "| `{}` | {} |",
            command.id,
            results.tool(&command.tool)
        );
        for one in &found {
            let _ = write!(text, " {} |", one.map(time).unwrap_or_default());
        }
        let most = found.iter().flatten().copied().fold(f64::MAX, f64::min);
        let _ = writeln!(
            text,
            " {} |",
            found[0].map(|one| times(one / most)).unwrap_or_default()
        );
    }
    text
}

/// Wall time by size of the input.
fn sizes(results: &Results, inputs: &[&str], commands: &[&str]) -> String {
    let mut text = "| Command | Tool |".to_owned();
    for input in inputs {
        let reads = results.inputs.get(*input).map_or(0, |d| d.reads);
        let _ = write!(text, " {} reads |", grouped(reads));
    }
    text += "\n| --- | --- |";
    text += &" ---: |".repeat(inputs.len());
    text.push('\n');
    for id in commands {
        let Some(command) = results.manifest.command.iter().find(|c| c.id == *id) else {
            continue;
        };
        let _ = write!(text, "| `{id}` | {} |", results.tool(&command.tool));
        for input in inputs {
            let cell = match results.wall(command, input, 1) {
                Some(seconds) => {
                    let bytes = results
                        .measurement(id, input, 1)
                        .map_or(0, |m| peak(&m.runs));
                    format!("{}, {}", time(seconds), memory(bytes))
                }
                None => results
                    .measurement(id, input, 1)
                    .and_then(|m| m.message.clone())
                    .unwrap_or_else(|| "not timed".to_owned())
                    .replace('|', "/"),
            };
            let _ = write!(text, " {cell} |");
        }
        text.push('\n');
    }
    text
}

// ---------------------------------------------------------------------------
// Charts
// ---------------------------------------------------------------------------

const SURFACE: &str = "#ffffff";
const INK: &str = "#191919";
const SOFT: &str = "#666666";
const GRID: &str = "#e6e6e6";
/// Ours, DamageProfiler, metaDMG, and the one other tool of a line chart.
const SERIES: [&str; 4] = ["#257de0", "#f47230", "#00b894", "#6a4ce2"];
const OTHERS: &str = "#8c8c8c";

fn escaped(text: &str) -> String {
    text.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

struct Svg {
    body: String,
    width: f64,
    height: f64,
}

impl Svg {
    fn new(width: f64, height: f64, title: &str, below: &str) -> Self {
        let mut svg = Self {
            body: String::new(),
            width,
            height,
        };
        svg.text((20.0, 28.0), "start", (INK, 15, 600), title);
        svg.text((20.0, 48.0), "start", (SOFT, 12, 400), below);
        svg
    }

    fn text(
        &mut self,
        (x, y): (f64, f64),
        anchor: &str,
        (ink, size, weight): (&str, u32, u32),
        text: &str,
    ) {
        let _ = writeln!(
            self.body,
            "<text x=\"{x:.1}\" y=\"{y:.1}\" text-anchor=\"{anchor}\" fill=\"{ink}\" \
             font-size=\"{size}\" font-weight=\"{weight}\">{}</text>",
            escaped(text)
        );
    }

    fn line(&mut self, (x1, y1): (f64, f64), (x2, y2): (f64, f64), ink: &str, width: f64) {
        let _ = writeln!(
            self.body,
            "<line x1=\"{x1:.1}\" y1=\"{y1:.1}\" x2=\"{x2:.1}\" y2=\"{y2:.1}\" stroke=\"{ink}\" \
             stroke-width=\"{width}\" stroke-linecap=\"round\"/>"
        );
    }

    fn dot(&mut self, (x, y): (f64, f64), ink: &str, title: &str) {
        let _ = writeln!(
            self.body,
            "<circle cx=\"{x:.1}\" cy=\"{y:.1}\" r=\"5\" fill=\"{ink}\" stroke=\"{SURFACE}\" \
             stroke-width=\"2\"><title>{}</title></circle>",
            escaped(title)
        );
    }

    fn finish(self) -> String {
        format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {w} {h}\" width=\"{w}\" \
             height=\"{h}\" font-family=\"Helvetica, Arial, sans-serif\" role=\"img\">\n\
             <rect width=\"{w}\" height=\"{h}\" fill=\"{SURFACE}\"/>\n{}</svg>\n",
            self.body,
            w = self.width,
            h = self.height,
        )
    }
}

fn power_of_ten(power: i32) -> f64 {
    let whole = (0..power.unsigned_abs()).fold(1.0, |value, _| value * 10.0);
    if power < 0 { 1.0 / whole } else { whole }
}

/// The powers of ten around the values.
#[allow(clippy::cast_possible_truncation)]
fn decades(values: &[f64]) -> (i32, i32) {
    let least = values.iter().copied().fold(f64::MAX, f64::min);
    let most = values.iter().copied().fold(0.0, f64::max);
    let (low, high) = (log10(least).floor() as i32, log10(most).ceil() as i32);
    (low, high.max(low + 1))
}

/// A mark of a chart of one value for each command.
struct Mark {
    name: String,
    ours: bool,
    value: f64,
    shown: String,
}

/// One dot for each command on a logarithmic axis. Bars would need a zero.
fn dots(title: &str, below: &str, marks: &[Mark], tick: &dyn Fn(f64) -> String) -> String {
    const LEFT: f64 = 300.0;
    const RIGHT: f64 = 690.0;
    const TOP: f64 = 74.0;
    const ROW: f64 = 26.0;
    #[allow(clippy::cast_precision_loss)]
    let bottom = TOP + ROW * marks.len() as f64;
    let mut svg = Svg::new(800.0, bottom + 40.0, title, below);
    let values: Vec<f64> = marks.iter().map(|m| m.value).collect();
    let (low, high) = decades(&values);
    let place =
        |v: f64| LEFT + (log10(v) - f64::from(low)) / f64::from(high - low) * (RIGHT - LEFT);
    for power in low..=high {
        let value = power_of_ten(power);
        let x = place(value);
        svg.line((x, TOP - 4.0), (x, bottom), GRID, 1.0);
        svg.text((x, bottom + 18.0), "middle", (SOFT, 11, 400), &tick(value));
    }
    #[allow(clippy::cast_precision_loss)]
    for (n, mark) in marks.iter().enumerate() {
        let y = TOP + ROW * (n as f64 + 0.5);
        let (ink, weight) = if mark.ours {
            (SERIES[0], 600)
        } else {
            (OTHERS, 400)
        };
        svg.text((LEFT - 14.0, y + 4.0), "end", (INK, 12, weight), &mark.name);
        svg.dot(
            (place(mark.value), y),
            ink,
            &format!("{}: {}", mark.name, mark.shown),
        );
        svg.text(
            (place(mark.value) + 11.0, y + 4.0),
            "start",
            (INK, 12, weight),
            &mark.shown,
        );
    }
    svg.finish()
}

struct Line {
    name: String,
    ink: &'static str,
    points: Vec<(f64, f64)>,
}

/// Lines on two logarithmic axes, with a legend and the last value of each.
fn lines(
    (title, below): (&str, &str),
    series: &[Line],
    ticks: &[(f64, String)],
    tick: &dyn Fn(f64) -> String,
) -> String {
    const LEFT: f64 = 80.0;
    const RIGHT: f64 = 690.0;
    const TOP: f64 = 100.0;
    const BOTTOM: f64 = 370.0;
    let mut svg = Svg::new(800.0, 420.0, title, below);
    let values: Vec<f64> = series
        .iter()
        .flat_map(|l| l.points.iter().map(|p| p.1))
        .collect();
    let (low, high) = decades(&values);
    let (first, last) = (log10(ticks[0].0), log10(ticks[ticks.len() - 1].0));
    let across = |v: f64| LEFT + (log10(v) - first) / (last - first) * (RIGHT - LEFT);
    let up = |v: f64| BOTTOM - (log10(v) - f64::from(low)) / f64::from(high - low) * (BOTTOM - TOP);
    for power in low..=high {
        let value = power_of_ten(power);
        svg.line((LEFT, up(value)), (RIGHT, up(value)), GRID, 1.0);
        svg.text(
            (LEFT - 10.0, up(value) + 4.0),
            "end",
            (SOFT, 11, 400),
            &tick(value),
        );
    }
    for (value, name) in ticks {
        svg.text(
            (across(*value), BOTTOM + 20.0),
            "middle",
            (SOFT, 11, 400),
            name,
        );
    }
    let mut x = 20.0;
    for line in series {
        let ink = line.ink;
        svg.line((x, 72.0), (x + 18.0, 72.0), ink, 2.0);
        svg.text((x + 25.0, 76.0), "start", (INK, 12, 400), &line.name);
        #[allow(clippy::cast_precision_loss)]
        let width = line.name.chars().count() as f64 * 6.6;
        x += 25.0 + width + 22.0;
        for pair in line.points.windows(2) {
            svg.line(
                (across(pair[0].0), up(pair[0].1)),
                (across(pair[1].0), up(pair[1].1)),
                ink,
                2.0,
            );
        }
        for (a, b) in &line.points {
            svg.dot(
                (across(*a), up(*b)),
                ink,
                &format!("{}: {}", line.name, time(*b)),
            );
        }
        if let Some((a, b)) = line.points.last() {
            svg.text(
                (across(*a) + 11.0, up(*b) + 4.0),
                "start",
                (INK, 12, 400),
                &time(*b),
            );
        }
    }
    svg.finish()
}

/// The commands of a task on one input that have a time to show.
fn marks(results: &Results, task: &str, input: &str, of_memory: bool) -> Vec<Mark> {
    results
        .manifest
        .command
        .iter()
        .filter(|c| c.task == task)
        .filter_map(|c| {
            let seconds = results.wall(c, input, 1)?;
            let ours = c.tool == OURS;
            // Our commands go by what they do, the others by their tool.
            let name = if ours {
                format!("{} {}", results.tool(OURS), &c.id[start(task).len()..])
            } else {
                results.tool(&c.tool)
            };
            let bytes = peak(&results.measurement(&c.id, input, 1)?.runs);
            #[allow(clippy::cast_precision_loss)]
            let (value, shown) = if of_memory {
                (bytes as f64 / f64::from(1 << 20), memory(bytes))
            } else {
                (seconds, time(seconds))
            };
            Some(Mark {
                name,
                ours,
                value,
                shown,
            })
        })
        .collect()
}

fn time_tick(seconds: f64) -> String {
    if seconds < 1.0 {
        format!("{seconds} s")
    } else {
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let whole = seconds as u64;
        format!("{} s", grouped(whole))
    }
}

fn memory_tick(mib: f64) -> String {
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let whole = mib as u64;
    format!("{} MiB", grouped(whole))
}

/// The commands of the two line charts.
const SCALED: [&str; 4] = [
    "t1-legacy",
    "t1-damageprofiler",
    "t1-metadmg",
    "t1-mapdamage",
];
const THREADS_ON: &str = "motala12-10m";
const THREADED: [&str; 3] = ["t1-profile", "t1-metadmg", "t1-pmdshodh"];
/// Of one sample, so that nothing but the size differs.
const SIZES: [&str; 3] = ["motala12-100k", "motala12-1m", "motala12-10m"];

/// Every chart with its file name. One without data is left out.
#[allow(clippy::cast_precision_loss)]
fn charts(results: &Results, page: &str) -> Vec<(String, String)> {
    let mut charts = Vec::new();
    // `![…](images/benchmarks/t1-motala12-time.svg)` asks for a chart.
    for (task, input, what) in wanted(page) {
        let of_memory = what == "memory";
        let marks = marks(results, &task, &input, of_memory);
        if marks.len() < 2 {
            continue;
        }
        let reads = results.inputs.get(&input).map_or(0, |d| d.reads);
        let (word, tick): (&str, &dyn Fn(f64) -> String) = if of_memory {
            ("Peak memory", &memory_tick)
        } else {
            ("Wall time", &time_tick)
        };
        let below = format!(
            "{word}, one thread, {input}, {} reads. Logarithmic axis; less is better",
            grouped(reads)
        );
        let title = &results.manifest.tasks[&task].title;
        charts.push((
            format!("{}{input}-{what}.svg", start(&task)),
            dots(title, &below, &marks, tick),
        ));
    }
    let line = |id: &str, points: Vec<(f64, f64)>| {
        let command = results.manifest.command.iter().find(|c| c.id == id)?;
        let name = if command.tool == OURS {
            format!("{} {}", results.tool(OURS), &id[3..])
        } else {
            results.tool(&command.tool)
        };
        // A tool has the same colour in every chart.
        let ink = SERIES[match command.tool.as_str() {
            OURS => 0,
            "damageprofiler" => 1,
            "metadmg" => 2,
            _ => 3,
        }];
        (points.len() > 1).then_some(Line { name, ink, points })
    };
    let command = |id: &str| results.manifest.command.iter().find(|c| c.id == id);
    let series: Vec<Line> = THREADED
        .iter()
        .filter_map(|id| {
            let points = results
                .manifest
                .settings
                .thread_series
                .iter()
                .filter_map(|n| {
                    let seconds = results.wall(command(id)?, THREADS_ON, *n)?;
                    Some((f64::from(*n), seconds))
                })
                .collect();
            line(id, points)
        })
        .collect();
    if series.len() > 1 {
        let ticks: Vec<(f64, String)> = results
            .manifest
            .settings
            .thread_series
            .iter()
            .map(|n| {
                (
                    f64::from(*n),
                    format!("{n} threads").replace("1 threads", "1 thread"),
                )
            })
            .collect();
        charts.push((
            "threads.svg".to_owned(),
            lines(
                (
                    "More threads",
                    "Wall time, 10 million reads (motala12-10m). Both axes are logarithmic; less is better",
                ),
                &series,
                &ticks,
                &time_tick,
            ),
        ));
    }
    let reads = |input: &str| results.inputs.get(input).map(|d| d.reads as f64);
    let series: Vec<Line> = SCALED
        .iter()
        .filter_map(|id| {
            let points = SIZES
                .iter()
                .filter_map(|input| Some((reads(input)?, results.wall(command(id)?, input, 1)?)))
                .collect();
            line(id, points)
        })
        .collect();
    let ticks: Vec<(f64, String)> = SIZES
        .iter()
        .filter_map(|input| {
            let n = reads(input)?;
            Some((n, format!("{} million", (n / 1e5).round() / 10.0)))
        })
        .collect();
    if series.len() > 1 && ticks.len() > 1 {
        charts.push((
            "size.svg".to_owned(),
            lines(
                (
                    "More reads",
                    "Wall time by number of reads, one thread. Both axes are logarithmic; less is better",
                ),
                &series,
                &ticks,
                &time_tick,
            ),
        ));
    }
    charts
}

/// Task, input and `time` or `memory` of the charts of single commands that the page shows.
fn wanted(page: &str) -> Vec<(String, String, String)> {
    page.split("(images/benchmarks/")
        .skip(1)
        .filter_map(|rest| {
            let name = rest.split_once(".svg)")?.0;
            let (task, rest) = name.split_once('-')?;
            let (input, what) = rest.rsplit_once('-')?;
            Some((task.to_uppercase(), input.to_owned(), what.to_owned()))
        })
        .collect()
}

/// Replaces what is between `<!-- name -->` and `<!-- end -->`.
fn fill(page: &str, name: &str, table: &str) -> Result<String> {
    let mark = format!("<!-- {name} -->");
    let (before, rest) = page
        .split_once(&mark)
        .with_context(|| format!("{PAGE} has no `{mark}`"))?;
    let (_, after) = rest
        .split_once("<!-- end -->")
        .with_context(|| format!("{PAGE}: `{mark}` has no end"))?;
    ensure!(!after.contains(&mark), "{PAGE} has `{mark}` twice");
    Ok(format!(
        "{before}{mark}\n\n{}\n\n<!-- end -->{after}",
        table.trim()
    ))
}

/// The page and the charts from the results that are there.
fn made(root: &Path) -> Result<(String, Vec<(String, String)>)> {
    let results = Results::read(root)?;
    let mut page = fs::read_to_string(root.join(PAGE))?;
    for (name, table) in [
        ("machine", machine_table(&results.machine)),
        ("summary", summary(&results)),
        ("tasks", tasks(&results)),
        ("paper", paper(&results)),
        ("threads", threads(&results, THREADS_ON)),
        ("sizes", sizes(&results, &SIZES, &SCALED)),
        ("compared", compared(&results)),
        ("commands", commands(&results)),
    ] {
        page = fill(&page, name, &table)?;
    }
    let charts = charts(&results, &page);
    Ok((page, charts))
}

pub fn report() -> Result<()> {
    let root = golden::repo_root()?;
    let (page, charts) = made(&root)?;
    fs::create_dir_all(root.join(IMAGES))?;
    for (name, svg) in &charts {
        fs::write(root.join(IMAGES).join(name), svg)?;
    }
    fs::write(root.join(PAGE), page)?;
    println!("wrote {PAGE} and {} charts", charts.len());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run(wall_s: f64) -> Run {
        Run {
            wall_s,
            cpu_s: wall_s,
            peak_bytes: 5 << 20,
        }
    }

    fn measurement(command: &str, input: &str, threads: u32, walls: &[f64]) -> Measurement {
        Measurement {
            command: command.into(),
            input: input.into(),
            threads,
            tool: "x".into(),
            version: "1".into(),
            date: "2026-12-29T00:00:00Z".into(),
            prepare: vec![],
            run: vec![],
            status: if walls.is_empty() {
                Status::TimeLimit
            } else {
                Status::Ok
            },
            message: walls.is_empty().then(|| "stopped after 90 minutes".into()),
            load: 1.0,
            prepare_runs: vec![],
            runs: walls.iter().copied().map(run).collect(),
        }
    }

    fn results() -> Results {
        let comparison = |command: &str, input: &str, difference| Comparison {
            command: command.into(),
            input: input.into(),
            threads: 1,
            difference,
            allowed: 0.0,
            detail: "x | y".into(),
        };
        let mut collated = measurement("t1-metadmg", "tu7", 1, &[4.0]);
        collated.prepare_runs = vec![run(6.0)];
        Results {
            manifest: load(&golden::repo_root().unwrap()).unwrap(),
            machine: Machine {
                model: "M".into(),
                processor: "P".into(),
                performance_cores: 1,
                efficiency_cores: 1,
                memory_bytes: 1 << 30,
                storage: "S".into(),
                system: "macOS".into(),
                kernel: "Darwin".into(),
                hyperfine: "h".into(),
                rustc: "r".into(),
            },
            inputs: BTreeMap::from([
                ("tu7".to_owned(), Described { reads: 21_321 }),
                ("motala12-1m".to_owned(), Described { reads: 94_818_734 }),
            ]),
            measurements: vec![
                measurement("t1-legacy", "tu7", 1, &[2.0, 1.0, 3.0]),
                measurement("t1-damageprofiler", "tu7", 1, &[20.0, 21.0, 19.0]),
                measurement("t1-damageprofiler-0.4.9", "tu7", 1, &[30.0]),
                measurement("t1-profile", "tu7", 1, &[1.0]),
                measurement("t1-bam2prof", "tu7", 1, &[7.0]),
                measurement("t1-mapdamage", "tu7", 1, &[]),
                collated,
                measurement("t1-legacy", "motala12-1m", 1, &[100.0]),
                measurement("t1-damageprofiler", "motala12-1m", 1, &[500.0]),
                measurement("t1-legacy", "motala12-1m", 4, &[25.0]),
            ],
            comparisons: vec![
                comparison("t1-damageprofiler", "tu7", 0.0),
                comparison("t1-damageprofiler", "motala12-1m", 0.0),
                comparison("t1-damageprofiler-0.4.9", "tu7", 1.0),
                comparison("t1-metadmg", "tu7", 0.0),
            ],
        }
    }

    fn row<'a>(table: &'a str, start: &str) -> &'a str {
        table.lines().find(|l| l.starts_with(start)).unwrap()
    }

    #[test]
    fn a_time_is_shown_only_if_the_output_agrees() {
        let table = task_table(&results(), "T1", "tu7");
        assert_eq!(
            row(&table, "| `t1-damageprofiler` "),
            "| `t1-damageprofiler` | DamageProfiler 1.1 | 20.0 s | 19.0 s to 21.0 s | 20.0 s | 5.0 MiB |  | 10× |  |"
        );
        assert_eq!(
            row(&table, "| `t1-damageprofiler-0.4.9` "),
            "| `t1-damageprofiler-0.4.9` | DamageProfiler 0.4.9 | output differs: x / y | | | | | | |"
        );
        assert!(row(&table, "| `t1-bam2prof` ").contains("output not compared"));
        assert!(row(&table, "| `t1-mapdamage` ").contains("stopped after 90 minutes"));
        // Four seconds and six to prepare, against one.
        assert!(row(&table, "| `t1-metadmg` ").ends_with("| 6.00 s | 4.0× | 10× |"));
        assert!(table.contains("- `t1-metadmg`: needs the reads grouped by name."));
    }

    #[test]
    fn a_comparison_counts_for_its_own_threads_only() {
        let results = results();
        let mut commands = results.manifest.command.iter();
        let command = commands.find(|c| c.id == "t1-metadmg").unwrap();
        assert!(results.agrees(command, "tu7", 1).is_ok());
        assert!(results.agrees(command, "tu7", 4).is_err());
    }

    #[test]
    fn the_peak_is_that_of_the_largest_run() {
        let runs = [3, 9, 5].map(|peak_bytes| Run {
            peak_bytes,
            ..run(1.0)
        });
        assert_eq!(peak(&runs), 9);
    }

    #[test]
    fn the_summary_has_the_range() {
        let table = summary(&results());
        assert!(row(&table, "| T1 | DamageProfiler 1.1 ").contains("| 2 | 5.0× to 10× |"));
        assert!(row(&table, "| T1 | metaDMG").contains("| 1 | 4.0× |"));
        assert!(!table.contains("0.4.9") && !table.contains("bam2prof"));
    }

    #[test]
    fn threads_and_sizes() {
        let results = results();
        let table = threads(&results, "motala12-1m");
        assert_eq!(
            table.lines().last().unwrap(),
            "| `t1-legacy` | damageprofiler-rs | 1.7 min |  | 25.0 s |  |  | 4.0× |"
        );
        let table = sizes(
            &results,
            &["tu7", "motala12-1m"],
            &["t1-damageprofiler", "t1-mapdamage"],
        );
        assert!(table.contains("| 21,321 reads | 94,818,734 reads |"));
        assert!(
            row(&table, "| `t1-damageprofiler` ")
                .contains("| 20.0 s, 5.0 MiB | 8.3 min, 5.0 MiB |")
        );
        assert!(
            row(&table, "| `t1-mapdamage` ").contains("| stopped after 90 minutes | not timed |")
        );
    }

    #[test]
    fn numbers_have_a_suitable_unit() {
        let shown = [0.0123, 1.234, 12.34, 123.4, 7200.0].map(time);
        assert_eq!(shown, ["12 ms", "1.23 s", "12.3 s", "2.1 min", "2.0 h"]);
        assert_eq!(memory(6 << 20), "6.0 MiB");
        assert_eq!(memory(600 << 20), "600 MiB");
        assert_eq!(memory(3 << 30), "3.0 GiB");
        assert_eq!([times(1.25), times(12.5)], ["1.2×", "12×"]);
        assert_eq!(decades(&[0.02, 30.0]), (-2, 2));
        assert_eq!(decades(&[1.0]), (0, 1));
    }

    #[test]
    fn a_page_is_filled() {
        let page = "a <!-- x --> old <!-- end --> b";
        let new = fill(page, "x", "| t |\n").unwrap();
        assert_eq!(new, "a <!-- x -->\n\n| t |\n\n<!-- end --> b");
        assert_eq!(fill(&new, "x", "| t |").unwrap(), new);
        assert!(fill(page, "y", "").is_err());
        assert!(fill("<!-- x --> <!-- end --> <!-- x --> <!-- end -->", "x", "").is_err());
    }

    #[test]
    fn charts_are_those_of_the_page() {
        let page = "![a](images/benchmarks/t1-tu7-time.svg) ![b](images/benchmarks/t1-tu7-memory.svg) \
                    ![c](images/benchmarks/threads.svg)";
        let charts = charts(&results(), page);
        let names: Vec<&str> = charts.iter().map(|(name, _)| name.as_str()).collect();
        assert_eq!(names, ["t1-tu7-time.svg", "t1-tu7-memory.svg"]);
        let svg = &charts[0].1;
        // Two of ours, DamageProfiler 1.1 and metaDMG.
        assert_eq!(svg.matches("<circle").count(), 4);
        assert_eq!(svg.matches(SERIES[0]).count(), 2);
        assert!(svg.contains(">DamageProfiler 1.1<") && !svg.contains("0.4.9"));
    }

    /// Whoever changes the results or the report runs `cargo xtask bench report`.
    #[test]
    fn the_report_is_that_of_the_results() {
        let root = golden::repo_root().unwrap();
        if !root.join(PAGE).exists() {
            return;
        }
        let (page, charts) = made(&root).unwrap();
        assert!(
            page == fs::read_to_string(root.join(PAGE)).unwrap(),
            "{PAGE}"
        );
        for (name, svg) in charts {
            let there = fs::read_to_string(root.join(IMAGES).join(&name)).unwrap_or_default();
            assert!(svg == there, "{name}");
        }
        for rest in page.split("(images/benchmarks/").skip(1) {
            let name = rest.split(')').next().unwrap();
            assert!(root.join(IMAGES).join(name).exists(), "{name}");
        }
    }
}
