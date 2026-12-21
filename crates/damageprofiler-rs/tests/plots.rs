//! The plots of `profile`: `plots/damage.svg`, `plots/lengths.svg`,
//! `plots/edit_distance.svg` and `plots/identity.svg`.
//!
//! The plots are read as XML and their marks are put against the tables of
//! the same run: each point of a damage curve against `frequencies.tsv`, each
//! column against `lengths.tsv`, `edit_distance.tsv` and `identity.tsv`. How
//! a plot looks is not tested here.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Output;

use assert_cmd::Command;

const PLOTS: [&str; 4] = [
    "damage.svg",
    "lengths.svg",
    "edit_distance.svg",
    "identity.svg",
];

/// The plot area of the damage plot, in pixels from the top: the top of the
/// axis and its 0.
const DAMAGE_TOP: f64 = 124.0;
const BASE: f64 = 364.0;

/// Numbers in the plots have two decimals at most.
const ROUNDING: f64 = 0.005 + 1e-9;

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures")
        .join(name)
}

/// The output of one run.
struct Run {
    output: Output,
    directory: PathBuf,
}

impl Run {
    fn stderr(&self) -> String {
        String::from_utf8_lossy(&self.output.stderr).into_owned()
    }

    fn text(&self, name: &str) -> String {
        fs::read_to_string(self.directory.join(name)).unwrap_or_else(|error| {
            panic!("{name}: {error}\n{}", self.stderr());
        })
    }

    fn plot(&self, name: &str) -> String {
        self.text(&format!("plots/{name}"))
    }

    /// The rows of a table of the stratum `all`, as column name to value.
    fn table(&self, name: &str) -> Vec<BTreeMap<String, String>> {
        let text = self.text(name);
        let mut lines = text.lines();
        let header: Vec<&str> = lines.next().expect("a header").split('\t').collect();
        lines
            .map(|line| {
                header
                    .iter()
                    .zip(line.split('\t'))
                    .map(|(key, value)| ((*key).to_owned(), value.to_owned()))
                    .collect::<BTreeMap<_, _>>()
            })
            .filter(|row| row["stratum"] == "all")
            .collect()
    }
}

/// Runs `profile` with the output in a directory of its own.
fn profile(test: &str, input: &str, more: &[&str], stdin: Option<&Path>) -> Run {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("plots")
        .join(test);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old output removed");
    }
    let mut command = Command::cargo_bin("damageprofiler-rs").expect("binary built");
    command.arg("profile").arg("-i");
    if input == "-" {
        command.arg("-");
    } else {
        command.arg(fixture(input));
    }
    command.arg("-o").arg(&directory).args(more);
    if let Some(stdin) = stdin {
        command.pipe_stdin(stdin).expect("standard input");
    }
    let output = command.output().expect("the command runs");
    Run { output, directory }
}

/// The text of a node's `<title>` child.
fn title_of(node: roxmltree::Node<'_, '_>) -> Option<String> {
    node.children()
        .find(|child| child.has_tag_name("title"))
        .and_then(|title| title.text())
        .map(str::to_owned)
}

/// The text of the document's `<desc>`.
fn description(document: &roxmltree::Document<'_>) -> String {
    document
        .descendants()
        .find(|node| node.has_tag_name("desc"))
        .and_then(|node| node.text())
        .expect("a description")
        .to_owned()
}

/// The top of the frequency axis, as the description of the damage plot
/// says it: "… on one scale from 0 to 0.06."
fn axis_top(document: &roxmltree::Document<'_>) -> f64 {
    let description = description(document);
    let (_, top) = description
        .rsplit_once(" from 0 to ")
        .expect("the scale in the description");
    top.trim_end_matches('.').parse().expect("a number")
}

/// The numbers of a path, in pairs of x and y.
fn points_of_path(d: &str) -> Vec<(f64, f64)> {
    let numbers: Vec<f64> = d
        .split_whitespace()
        .map(|token| token.trim_start_matches(['M', 'L', 'Q']))
        .filter(|token| !token.is_empty() && *token != "Z")
        .map(|token| token.parse().expect("a number"))
        .collect();
    assert_eq!(numbers.len() % 2, 0, "{d}");
    numbers.chunks(2).map(|pair| (pair[0], pair[1])).collect()
}

/// The points of the curves of one end, by name: path points and dots.
fn curves(document: &roxmltree::Document<'_>, clip: &str) -> BTreeMap<String, Vec<(f64, f64)>> {
    let group = document
        .descendants()
        .find(|node| node.attribute("clip-path") == Some(&format!("url(#{clip})")))
        .expect("the group of an end");
    let mut curves: BTreeMap<String, Vec<(f64, f64)>> = BTreeMap::new();
    for mark in group.children().filter(roxmltree::Node::is_element) {
        let name = title_of(mark).expect("a named mark");
        let points = curves.entry(name).or_default();
        match mark.tag_name().name() {
            "path" => points.extend(points_of_path(mark.attribute("d").expect("d"))),
            "circle" => points.push((
                mark.attribute("cx").expect("cx").parse().expect("x"),
                mark.attribute("cy").expect("cy").parse().expect("y"),
            )),
            other => panic!("a {other} among the curves"),
        }
    }
    curves
}

/// The frequencies of `frequencies.tsv` of one end, by substitution,
/// position 1 first; `None` for `NA`.
fn frequencies(run: &Run, end: &str) -> BTreeMap<String, Vec<Option<f64>>> {
    let mut frequencies: BTreeMap<String, Vec<Option<f64>>> = BTreeMap::new();
    for row in run.table("frequencies.tsv") {
        if row["end"] != end {
            continue;
        }
        for (key, value) in &row {
            if key.len() == 3 && key.as_bytes()[1] == b'>' {
                frequencies
                    .entry(key.clone())
                    .or_default()
                    .push((value != "NA").then(|| value.parse().expect("a frequency")));
            }
        }
    }
    frequencies
}

/// Puts the curves of both ends against `frequencies.tsv`: one point for
/// each position up to `positions` that has a frequency, in the order of the
/// positions from the outer edge of its panel, at the height of the
/// frequency on an axis from 0 to `top`.
fn assert_curves_are_the_frequencies(run: &Run, positions: usize, top: f64) {
    let text = run.plot("damage.svg");
    let document = roxmltree::Document::parse(&text).expect("XML");
    assert!(
        (axis_top(&document) - top).abs() < 1e-9,
        "{}",
        description(&document)
    );
    let y = |frequency: f64| BASE - frequency / top * (BASE - DAMAGE_TOP);
    for (end, clip, outwards) in [("5p", "five-prime", 1.0), ("3p", "three-prime", -1.0)] {
        let expected = frequencies(run, end);
        let mut drawn = curves(&document, clip);
        assert_eq!(expected.len(), 12, "{end}");
        for (name, values) in &expected {
            let shown: Vec<f64> = values.iter().take(positions).flatten().copied().collect();
            let mut points = drawn.remove(name).unwrap_or_default();
            // Position 1 at the outer edge: leftmost at the 5' end,
            // rightmost at the 3' end.
            points.sort_by(|a, b| (outwards * a.0).total_cmp(&(outwards * b.0)));
            assert_eq!(points.len(), shown.len(), "{end} {name}");
            for (index, ((_, drawn), frequency)) in points.iter().zip(&shown).enumerate() {
                assert!(
                    (drawn - y(*frequency)).abs() <= ROUNDING,
                    "{end} {name} point {index}: {drawn} for {frequency}"
                );
            }
        }
        assert!(
            drawn.is_empty(),
            "{end}: curves not in the table: {drawn:?}"
        );
    }
}

/// The columns of a histogram, as the value and the reads their titles name,
/// with the height of each.
fn columns(text: &str) -> Vec<(u32, u64, f64)> {
    let document = roxmltree::Document::parse(text).expect("XML");
    document
        .descendants()
        .filter(|node| node.has_tag_name("path"))
        .map(|node| {
            let title = title_of(node).expect("a title");
            let (value, reads) = title.split_once(": ").expect("value: reads");
            let reads = reads
                .trim_end_matches(" reads")
                .trim_end_matches(" read")
                .replace(',', "");
            let points = points_of_path(node.attribute("d").expect("d"));
            let lowest = points.iter().map(|point| point.1).fold(f64::MIN, f64::max);
            let highest = points.iter().map(|point| point.1).fold(f64::MAX, f64::min);
            (
                value.parse().expect("a value"),
                reads.parse().expect("a number of reads"),
                lowest - highest,
            )
        })
        .collect()
}

/// Puts the columns of a histogram against the counts of a table: a column
/// for each count above 0, in order, and of a height in proportion to it.
fn assert_columns_are(text: &str, counts: &BTreeMap<u32, u64>) {
    let columns = columns(text);
    let named: BTreeMap<u32, u64> = columns
        .iter()
        .map(|&(value, reads, _)| (value, reads))
        .collect();
    let expected: BTreeMap<u32, u64> = counts
        .iter()
        .filter(|&(_, &count)| count > 0)
        .map(|(&value, &count)| (value, count))
        .collect();
    assert_eq!(named, expected);
    assert!(columns.windows(2).all(|pair| pair[0].0 < pair[1].0));
    let (_, most, tallest) = columns
        .iter()
        .copied()
        .max_by_key(|&(_, reads, _)| reads)
        .expect("a column");
    for (value, reads, height) in columns {
        let expected = tallest * reads as f64 / most as f64;
        assert!(
            (height - expected).abs() <= 2.0 * ROUNDING,
            "{value}: {height} high for {reads} reads, {expected} expected"
        );
    }
}

#[test]
fn four_plots_are_written_below_the_tables() {
    let run = profile("three", "basic.sam", &[], None);
    assert!(run.output.status.success(), "{}", run.stderr());
    assert!(
        run.stderr().contains("13 files written"),
        "{}",
        run.stderr()
    );
    let mut found: Vec<String> = fs::read_dir(run.directory.join("plots"))
        .expect("a plots directory")
        .map(|entry| {
            entry
                .expect("an entry")
                .file_name()
                .to_string_lossy()
                .into_owned()
        })
        .collect();
    found.sort();
    let mut expected = PLOTS.map(str::to_owned).to_vec();
    expected.sort();
    assert_eq!(found, expected);

    for name in PLOTS {
        let text = run.plot(name);
        let document = roxmltree::Document::parse(&text).unwrap_or_else(|error| {
            panic!("{name}: {error}");
        });
        let svg = document.root_element();
        assert_eq!(
            svg.tag_name().namespace(),
            Some("http://www.w3.org/2000/svg")
        );
        assert_eq!(svg.attribute("viewBox"), Some("0 0 720 420"), "{name}");
        assert_eq!(title_of(svg).as_deref(), Some("basic.sam"), "{name}");
        assert!(!description(&document).is_empty(), "{name}");
        // A name of the input, of a path or a time does not get into the
        // plots, so they are the same wherever they are drawn.
        assert!(!text.contains(&*run.directory.to_string_lossy()), "{name}");
    }
}

#[test]
fn damage_curves_are_the_frequencies() {
    let run = profile("curves", "basic.sam", &[], None);
    assert!(run.output.status.success(), "{}", run.stderr());
    let document_text = run.plot("damage.svg");
    let document = roxmltree::Document::parse(&document_text).expect("XML");
    let top = axis_top(&document);
    assert!(description(&document).contains("positions 1 to 25 "));
    assert_curves_are_the_frequencies(&run, 25, top);

    // The axis is chosen to hold the highest frequency shown.
    let highest = ["5p", "3p"]
        .iter()
        .flat_map(|end| frequencies(&run, end).into_values())
        .flat_map(|values| values.into_iter().take(25).flatten())
        .fold(0.0, f64::max);
    assert!(
        highest > 0.0 && highest <= top,
        "{highest} on an axis to {top}"
    );
}

#[test]
fn curves_break_where_a_position_has_no_frequency() {
    // Positions that no read reaches have no frequency.
    let run = profile(
        "gaps",
        "basic.sam",
        &["--window", "200", "--plot-positions", "200"],
        None,
    );
    assert!(run.output.status.success(), "{}", run.stderr());
    let missing = frequencies(&run, "5p")["C>T"]
        .iter()
        .filter(|value| value.is_none())
        .count();
    assert!(missing > 0, "every position of 200 has a frequency");
    let top = axis_top(&roxmltree::Document::parse(&run.plot("damage.svg")).expect("XML"));
    assert_curves_are_the_frequencies(&run, 200, top);
}

#[test]
fn ymax_fixes_the_axis_and_plot_positions_the_positions() {
    let run = profile(
        "fixed",
        "basic.sam",
        &["--ymax", "0.3", "--plot-positions", "10"],
        None,
    );
    assert!(run.output.status.success(), "{}", run.stderr());
    let text = run.plot("damage.svg");
    let document = roxmltree::Document::parse(&text).expect("XML");
    assert!(description(&document).contains("positions 1 to 10 "));
    assert_curves_are_the_frequencies(&run, 10, 0.3);
    let labels: Vec<&str> = document
        .descendants()
        .filter(|node| node.has_tag_name("text"))
        .filter_map(|node| node.text())
        .collect();
    for label in ["0.00", "0.30", "10", "Frequency"] {
        assert!(labels.contains(&label), "{label} not in {labels:?}");
    }
    assert!(!labels.contains(&"11"), "{labels:?}");

    // A top between two ticks.
    let between = profile("between", "basic.sam", &["--ymax", "0.37"], None);
    assert!(between.output.status.success(), "{}", between.stderr());
    assert_curves_are_the_frequencies(&between, 25, 0.37);

    // Below the frequencies: the curves leave the plot area and are cut off
    // at its edge, and are still where the frequencies put them.
    let low = profile("low", "basic.sam", &["--ymax", "0.0001"], None);
    assert!(low.output.status.success(), "{}", low.stderr());
    assert_curves_are_the_frequencies(&low, 25, 0.0001);
}

#[test]
fn columns_are_the_lengths_edit_distances_and_identities() {
    let run = profile("columns", "basic.sam", &[], None);
    assert!(run.output.status.success(), "{}", run.stderr());

    // Both strands together.
    let mut lengths = BTreeMap::new();
    for row in run.table("lengths.tsv") {
        *lengths
            .entry(row["length"].parse::<u32>().expect("a length"))
            .or_insert(0) += row["count"].parse::<u64>().expect("a count");
    }
    assert!(lengths.len() > 1, "{lengths:?}");
    assert_columns_are(&run.plot("lengths.svg"), &lengths);

    let distances: BTreeMap<u32, u64> = run
        .table("edit_distance.tsv")
        .iter()
        .map(|row| {
            (
                row["edit_distance"].parse().expect("a distance"),
                row["count"].parse().expect("a count"),
            )
        })
        .collect();
    assert!(!distances.is_empty());
    assert_columns_are(&run.plot("edit_distance.svg"), &distances);

    // In whole percent, rounded down like the tenths of the table.
    let mut percents = BTreeMap::new();
    for row in run.table("identity.tsv") {
        let (whole, _) = row["identity"].split_once('.').expect("one decimal");
        *percents
            .entry(whole.parse::<u32>().expect("a percent"))
            .or_insert(0) += row["count"].parse::<u64>().expect("a count");
    }
    assert!(percents.len() > 1, "{percents:?}");
    assert_columns_are(&run.plot("identity.svg"), &percents);
}

#[test]
fn a_title_is_written_as_text() {
    let title = "Sample <1> & \"2\" 's";
    let run = profile("title", "basic.sam", &["--title", title], None);
    assert!(run.output.status.success(), "{}", run.stderr());
    for name in PLOTS {
        let text = run.plot(name);
        let document = roxmltree::Document::parse(&text).expect("XML");
        assert_eq!(
            title_of(document.root_element()).as_deref(),
            Some(title),
            "{name}"
        );
        assert!(
            document
                .descendants()
                .any(|node| node.has_tag_name("text") && node.text() == Some(title)),
            "{name}"
        );
    }
}

#[test]
fn standard_input_is_named_so() {
    let run = profile("stdin", "-", &[], Some(&fixture("basic.sam")));
    assert!(run.output.status.success(), "{}", run.stderr());
    let text = run.plot("lengths.svg");
    let document = roxmltree::Document::parse(&text).expect("XML");
    assert_eq!(
        title_of(document.root_element()).as_deref(),
        Some("standard input")
    );
}

#[test]
fn no_reads_still_give_plots() {
    let run = profile("none", "header_only.sam", &[], None);
    assert!(run.output.status.success(), "{}", run.stderr());
    let damage = run.plot("damage.svg");
    let document = roxmltree::Document::parse(&damage).expect("XML");
    for clip in ["five-prime", "three-prime"] {
        assert!(curves(&document, clip).is_empty(), "{clip}");
    }
    for name in ["lengths.svg", "edit_distance.svg", "identity.svg"] {
        let text = run.plot(name);
        assert!(columns(&text).is_empty(), "{name}");
        let document = roxmltree::Document::parse(&text).expect("XML");
        assert!(
            document
                .descendants()
                .any(|node| node.has_tag_name("text") && node.text() == Some("No reads")),
            "{name}"
        );
    }
}

#[test]
fn no_plots_writes_none() {
    let run = profile("no-plots", "basic.sam", &["--no-plots"], None);
    assert!(run.output.status.success(), "{}", run.stderr());
    assert!(run.stderr().contains("9 files written"), "{}", run.stderr());
    assert!(!run.directory.join("plots").exists());
    assert!(run.directory.join("frequencies.tsv").exists());
    assert!(run.directory.join("report.html").exists());

    let run = profile(
        "no-plots-no-report",
        "basic.sam",
        &["--no-plots", "--no-report"],
        None,
    );
    assert!(run.output.status.success(), "{}", run.stderr());
    assert!(run.stderr().contains("8 files written"), "{}", run.stderr());
    assert!(!run.directory.join("plots").exists());
    assert!(!run.directory.join("report.html").exists());
}

#[test]
fn plot_options_that_do_not_fit_are_usage_errors() {
    for (test, more, says) in [
        (
            "with-ymax",
            &["--no-plots", "--no-report", "--ymax", "0.1"][..],
            "cannot be used with",
        ),
        (
            "with-positions",
            &["--no-plots", "--no-report", "--plot-positions", "5"],
            "cannot be used with",
        ),
        (
            "with-title",
            &["--no-plots", "--no-report", "--title", "a"],
            "cannot be used with",
        ),
        ("ymax-zero", &["--ymax", "0"], "above 0 and at most 1"),
        (
            "ymax-above-one",
            &["--ymax", "1.5"],
            "above 0 and at most 1",
        ),
        ("ymax-negative", &["--ymax=-0.1"], "above 0 and at most 1"),
        ("ymax-nan", &["--ymax", "NaN"], "above 0 and at most 1"),
        ("ymax-text", &["--ymax", "high"], "not a number"),
        (
            "positions-zero",
            &["--plot-positions", "0"],
            "--plot-positions",
        ),
        (
            "positions-beyond-window",
            &["--window", "10", "--plot-positions", "11"],
            "--plot-positions 11 is more than the 10 positions counted",
        ),
    ] {
        let run = profile(test, "basic.sam", more, None);
        assert_eq!(
            run.output.status.code(),
            Some(1),
            "{more:?}: {}",
            run.stderr()
        );
        assert!(run.stderr().contains(says), "{more:?}: {}", run.stderr());
        assert!(!run.directory.exists(), "{more:?}: output was written");
    }

    // As many positions as counted, and fewer counted than plotted unless
    // given.
    let run = profile("window", "basic.sam", &["--window", "10"], None);
    assert!(run.output.status.success(), "{}", run.stderr());
    let text = run.plot("damage.svg");
    assert!(
        description(&roxmltree::Document::parse(&text).expect("XML"))
            .contains("positions 1 to 10 ")
    );
}
