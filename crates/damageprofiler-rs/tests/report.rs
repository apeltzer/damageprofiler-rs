//! The report of `profile`, `report.html`.
//!
//! The page is read as XML, which it is written to be, and put against the
//! other files of the same run: its plots against the files in `plots/`,
//! its numbers against the tables, and the plots of each group against those
//! of a run on the reads of that group alone. That the script runs in a
//! browser is not tested here.

#[path = "../../damageprofiler-core/tests/common/many_reads.rs"]
mod many_reads;

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Output;

use assert_cmd::Command;

fn fixture(name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures")
        .join(name)
        .to_string_lossy()
        .into_owned()
}

fn work(test: &str) -> PathBuf {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("report")
        .join(test);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old output removed");
    }
    fs::create_dir_all(&directory).expect("directory made");
    directory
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

    /// The rows of a table, as column name to value.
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
                    .collect()
            })
            .collect()
    }
}

/// Runs `profile` with `args` and the output in a directory of its own.
fn profile(test: &str, args: &[&str]) -> Run {
    let directory = work(test).join("out");
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .arg("profile")
        .args(args)
        .arg("-o")
        .arg(&directory)
        .output()
        .expect("the command runs");
    let run = Run { output, directory };
    assert!(run.output.status.success(), "{test}: {}", run.stderr());
    run
}

fn parse(text: &str) -> roxmltree::Document<'_> {
    roxmltree::Document::parse_with_options(
        text,
        roxmltree::ParsingOptions {
            allow_dtd: true,
            ..roxmltree::ParsingOptions::default()
        },
    )
    .unwrap_or_else(|error| panic!("the report is not XML: {error}"))
}

/// The text of a node and everything in it.
fn text_of(node: roxmltree::Node<'_, '_>) -> String {
    node.descendants()
        .filter(roxmltree::Node::is_text)
        .filter_map(|node| node.text())
        .collect()
}

fn by_id<'a, 'input>(
    document: &'a roxmltree::Document<'input>,
    id: &str,
) -> Option<roxmltree::Node<'a, 'input>> {
    document
        .descendants()
        .find(|node| node.attribute("id") == Some(id))
}

fn has_class(node: roxmltree::Node<'_, '_>, class: &str) -> bool {
    node.attribute("class")
        .is_some_and(|classes| classes.split(' ').any(|name| name == class))
}

/// The four plots of a view as they are written in the page, with the
/// prefix of their ids taken out: what `plots/` would hold for its reads.
fn plots_of(text: &str, view: roxmltree::Node<'_, '_>) -> [String; 4] {
    ["damage-", "lengths-", "distances-", "identities-"].map(|prefix| {
        let svg = view
            .descendants()
            .find(|node| {
                node.has_tag_name("svg")
                    && node
                        .attribute("aria-labelledby")
                        .is_some_and(|ids| ids.starts_with(prefix))
            })
            .unwrap_or_else(|| panic!("no plot {prefix}"));
        format!("{}\n", text[svg.range()].replace(prefix, ""))
    })
}

/// The label, value and note of each tile of a view.
fn tiles(view: roxmltree::Node<'_, '_>) -> Vec<[String; 3]> {
    view.descendants()
        .filter(|node| has_class(*node, "tile"))
        .map(|tile| {
            let part = |class: &str| {
                tile.children()
                    .find(|node| has_class(*node, class))
                    .map(text_of)
                    .unwrap_or_default()
            };
            [part("label"), part("value"), part("note")]
        })
        .collect()
}

/// A frequency of `frequencies.tsv`, if it has one.
fn frequency(run: &Run, stratum: &str, end: &str, position: u32, name: &str) -> Option<f64> {
    run.table("frequencies.tsv")
        .into_iter()
        .find(|row| {
            row["stratum"] == stratum
                && row["end"] == end
                && row["position"] == position.to_string()
        })
        .and_then(|row| (row[name] != "NA").then(|| row[name].parse().expect("a number")))
}

fn decimals(value: Option<f64>, places: usize) -> String {
    value.map_or_else(|| "–".to_owned(), |value| format!("{value:.places$}"))
}

/// Mean and median of the lengths of a stratum in `lengths.tsv`, as the
/// report writes them.
fn length_texts(run: &Run, stratum: &str) -> (String, String) {
    let mut lengths: Vec<u64> = Vec::new();
    for row in run.table("lengths.tsv") {
        if row["stratum"] == stratum {
            let length: u64 = row["length"].parse().expect("a length");
            let count: usize = row["count"].parse().expect("a count");
            lengths.extend(std::iter::repeat_n(length, count));
        }
    }
    if lengths.is_empty() {
        return ("–".to_owned(), "–".to_owned());
    }
    lengths.sort_unstable();
    let middle = lengths.len() / 2;
    let median = if lengths.len().is_multiple_of(2) {
        (lengths[middle - 1] + lengths[middle]) as f64 / 2.0
    } else {
        lengths[middle] as f64
    };
    let mean = lengths.iter().sum::<u64>() as f64 / lengths.len() as f64;
    let text = |value: f64| {
        let text = format!("{value:.1}");
        text.strip_suffix(".0").unwrap_or(&text).to_owned()
    };
    (text(mean), text(median))
}

/// The mean edit distance of a stratum in `edit_distance.tsv` and its mean
/// identity in `identity.tsv`, as the report writes them.
fn distance_texts(run: &Run, stratum: &str) -> (String, String) {
    let mean = |file: &str, column: &str| {
        let (mut sum, mut reads) = (0.0, 0.0);
        for row in run.table(file) {
            if row["stratum"] == stratum {
                let count: f64 = row["count"].parse().expect("a count");
                sum += row[column].parse::<f64>().expect("a value") * count;
                reads += count;
            }
        }
        (reads > 0.0).then_some(sum / reads)
    };
    (
        decimals(mean("edit_distance.tsv", "edit_distance"), 2),
        mean("identity.tsv", "identity")
            .map_or_else(|| "–".to_owned(), |identity| format!("{identity:.1} %")),
    )
}

/// A whole number with commas between thousands.
fn grouped(value: u64) -> String {
    let digits = value.to_string();
    let mut out = String::new();
    for (index, digit) in digits.chars().enumerate() {
        if index > 0 && (digits.len() - index).is_multiple_of(3) {
            out.push(',');
        }
        out.push(digit);
    }
    out
}

/// A share in percent with one decimal, half rounded up.
fn percent(part: u64, whole: u64) -> String {
    let tenths = (part * 1000 + whole / 2) / whole;
    format!("{}.{} %", tenths / 10, tenths % 10)
}

#[test]
fn one_file_that_loads_nothing() {
    let run = profile("alone", &["-i", &fixture("basic.sam")]);
    assert!(
        run.stderr().contains("13 files written"),
        "{}",
        run.stderr()
    );
    let text = run.text("report.html");
    let document = parse(&text);
    let html = document.root_element();
    assert_eq!(html.tag_name().name(), "html");
    assert_eq!(html.attribute("lang"), Some("en"));
    for node in document.descendants().filter(roxmltree::Node::is_element) {
        assert!(!node.has_tag_name("link") && !node.has_tag_name("img"));
        for attribute in node.attributes() {
            let value = attribute.value();
            match attribute.name() {
                "src" => panic!("{} loads {value}", node.tag_name().name()),
                "href" => assert!(value.starts_with("#view-"), "a link to {value}"),
                _ => assert!(!value.contains("://"), "{}: {value}", attribute.name()),
            }
        }
    }
    let content = |tag: &str| {
        document
            .descendants()
            .filter(|node| node.has_tag_name(tag))
            .map(text_of)
            .collect::<String>()
    };
    let style = content("style");
    assert!(!style.contains("url(") && !style.contains("@import"));
    let script = content("script");
    assert!(!script.is_empty());
    for call in ["fetch", "XMLHttpRequest", "import(", "http", "eval"] {
        assert!(!script.contains(call), "{call}");
    }
    assert_eq!(
        text_of(
            document
                .descendants()
                .find(|node| node.has_tag_name("title"))
                .expect("a title")
        ),
        "basic.sam · damageprofiler-rs"
    );
    // The page holds no path of the output and no date.
    assert!(!text.contains(&*run.directory.to_string_lossy()));
    let date = text.as_bytes().windows(10).find(|window| {
        window.iter().enumerate().all(|(index, byte)| match index {
            4 | 7 => *byte == b'-',
            _ => byte.is_ascii_digit(),
        })
    });
    assert!(date.is_none(), "{:?}", date.map(String::from_utf8_lossy));
    // Without groups there is no table of them and nothing for the script
    // to swap in.
    assert!(by_id(&document, "groups").is_none());
    assert!(
        !document
            .descendants()
            .any(|node| node.has_tag_name("template"))
    );
}

#[test]
fn all_reads_are_shown_with_the_plot_files_and_the_numbers_of_the_tables() {
    let run = profile("all", &["-i", &fixture("basic.sam")]);
    let text = run.text("report.html");
    let document = parse(&text);
    let view = by_id(&document, "view").expect("the view");
    let plots = plots_of(&text, view);
    for (index, name) in [
        "damage.svg",
        "lengths.svg",
        "edit_distance.svg",
        "identity.svg",
    ]
    .iter()
    .enumerate()
    {
        assert_eq!(plots[index], run.text(&format!("plots/{name}")), "{name}");
    }

    let (mean, median) = length_texts(&run, "all");
    let (distance, identity) = distance_texts(&run, "all");
    assert_eq!(
        tiles(view),
        [
            [
                "Reads used".to_owned(),
                "60".to_owned(),
                "of 60 records".to_owned()
            ],
            [
                "C>T, first base at the 5′ end".to_owned(),
                decimals(frequency(&run, "all", "5p", 1, "C>T"), 3),
                "frequency".to_owned()
            ],
            [
                "G>A, last base at the 3′ end".to_owned(),
                decimals(frequency(&run, "all", "3p", 1, "G>A"), 3),
                "frequency".to_owned()
            ],
            ["Median length".to_owned(), median, format!("mean {mean}")],
            [
                "Mean edit distance".to_owned(),
                distance,
                format!("mean identity {identity}")
            ],
        ]
    );

    // The table of the two damage curves.
    let table = view
        .descendants()
        .find(|node| has_class(*node, "damage-table"))
        .expect("a table of the curves");
    let rows: Vec<Vec<String>> = table
        .descendants()
        .filter(|node| node.has_tag_name("tr"))
        .skip(1)
        .map(|row| {
            row.children()
                .filter(|cell| cell.is_element())
                .map(text_of)
                .collect()
        })
        .collect();
    assert_eq!(rows.len(), 25);
    for (index, row) in rows.iter().enumerate() {
        let position = index as u32 + 1;
        let expected = vec![
            position.to_string(),
            decimals(frequency(&run, "all", "5p", position, "C>T"), 4),
            decimals(frequency(&run, "all", "5p", position, "G>A"), 4),
            decimals(frequency(&run, "all", "3p", position, "C>T"), 4),
            decimals(frequency(&run, "all", "3p", position, "G>A"), 4),
        ];
        assert_eq!(row, &expected);
    }
}

#[test]
fn the_records_are_accounted_for_as_in_the_summary_file() {
    let run = profile("records", &["-i", &fixture("flags.sam")]);
    let document_text = run.text("report.html");
    let document = parse(&document_text);
    let summary: serde_json::Value =
        serde_json::from_str(&run.text("damageprofiler-rs.json")).expect("JSON");
    let reads = &summary["reads"];
    let lines: BTreeMap<String, String> = by_id(&document, "run")
        .expect("the section of the run")
        .descendants()
        .filter(|node| node.has_tag_name("tr"))
        .map(|row| {
            let cells: Vec<String> = row
                .children()
                .filter(|cell| cell.is_element())
                .map(text_of)
                .collect();
            (cells[0].clone(), cells[1].clone())
        })
        .collect();
    let number = |value: &serde_json::Value| grouped(value.as_u64().expect("a number"));
    assert_eq!(lines["Records read"], number(&reads["records"]));
    assert_eq!(lines["Reads used"], number(&reads["used"]));
    for (label, key) in [
        ("Left out: unmapped", "unmapped"),
        ("Left out: secondary alignments", "secondary"),
        ("Left out: supplementary alignments", "supplementary"),
        ("Left out: failing quality checks", "qc_fail"),
        ("Left out: duplicates", "duplicate"),
    ] {
        assert_eq!(lines[label], number(&reads["filtered"][key]), "{label}");
    }
    let left_out: u64 = [
        "unmapped",
        "secondary",
        "supplementary",
        "qc_fail",
        "duplicate",
    ]
    .iter()
    .map(|key| reads["filtered"][key].as_u64().expect("a number"))
    .sum();
    assert!(left_out > 0, "flags.sam has reads that are left out");
    for (label, key) in [
        ("Skipped: no usable MD tag and no reference", "md_unusable"),
        (
            "Skipped: alignment past the end of its reference sequence",
            "past_reference_end",
        ),
        (
            "Skipped: mapped but not on a reference sequence of the header",
            "unplaced",
        ),
    ] {
        assert_eq!(lines[label], number(&reads["skipped"][key]), "{label}");
    }
    assert_eq!(lines["Positions counted from each end"], "25");
    assert_eq!(lines["Reads grouped by"], "nothing");
}

#[test]
fn every_group_has_its_row_and_its_view() {
    let input = fixture("prefix_refs.sam");
    let run = profile("groups", &["-i", &input, "--by", "reference"]);
    let text = run.text("report.html");
    let document = parse(&text);
    let strata = run.table("strata.tsv");
    let used: u64 = strata[0]["reads"].parse().expect("a number");

    let rows: Vec<roxmltree::Node<'_, '_>> = by_id(&document, "groups")
        .expect("the table of groups")
        .descendants()
        .filter(|node| node.has_tag_name("tbody"))
        .flat_map(|body| body.children().filter(|row| row.has_tag_name("tr")))
        .collect();
    assert_eq!(rows.len(), strata.len());
    for (index, (row, stratum)) in rows.iter().zip(&strata).enumerate() {
        let name = &stratum["stratum"];
        let reads: u64 = stratum["reads"].parse().expect("a number");
        assert_eq!(row.attribute("data-name"), Some(name.as_str()));
        assert_eq!(row.attribute("data-view"), Some(index.to_string().as_str()));
        let (mean, median) = length_texts(&run, name);
        let (distance, identity) = distance_texts(&run, name);
        let cells: Vec<String> = row
            .children()
            .filter(|cell| cell.is_element())
            .map(text_of)
            .collect();
        assert_eq!(
            cells,
            [
                name.clone(),
                grouped(reads),
                percent(reads, used),
                decimals(frequency(&run, name, "5p", 1, "C>T"), 3),
                decimals(frequency(&run, name, "3p", 1, "G>A"), 3),
                mean,
                median,
                distance,
                identity,
            ],
            "{name}"
        );
        if index == 0 {
            continue;
        }

        // The view of the group, ready to be shown, with the plots of a run
        // on its reads alone under the title of the group.
        let template = by_id(&document, &format!("template-{index}")).expect("a view of the group");
        // The address of the view names no element, which a browser would
        // scroll to.
        assert!(by_id(&document, &format!("view-{index}")).is_none());
        assert!(template.has_tag_name("template"));
        let heading = template
            .children()
            .find(|node| node.has_tag_name("h2"))
            .expect("a heading");
        assert_eq!(text_of(heading), *name);
        assert_eq!(tiles(template)[0][1], grouped(reads));
        assert_eq!(
            tiles(template)[0][2],
            format!("{} of the reads used", percent(reads, used))
        );
        let alone = profile(
            &format!("group-{name}"),
            &[
                "-i",
                &input,
                "--references",
                name,
                "--title",
                &format!("prefix_refs.sam, {name}"),
            ],
        );
        let plots = plots_of(&text, template);
        for (index, file) in [
            "damage.svg",
            "lengths.svg",
            "edit_distance.svg",
            "identity.svg",
        ]
        .iter()
        .enumerate()
        {
            assert_eq!(
                plots[index],
                alone.text(&format!("plots/{file}")),
                "{name} {file}"
            );
        }
    }
}

/// SAM text of reads in `groups` read groups, `rg0000` on: read `index`
/// goes to the group `assign` gives it.
fn read_groups(
    directory: &Path,
    groups: usize,
    reads: usize,
    assign: impl Fn(usize) -> usize,
) -> String {
    let mut text = many_reads::header();
    for group in 0..groups {
        let _ = writeln!(text, "@RG\tID:rg{group:04}\tSM:s");
    }
    for (index, line) in many_reads::records(reads).iter().enumerate() {
        let _ = writeln!(text, "{line}\tRG:Z:rg{:04}", assign(index));
    }
    let path = directory.join("groups.sam");
    fs::write(&path, text).expect("file written");
    path.to_string_lossy().into_owned()
}

/// The groups of `strata.tsv` in the tables, in its order, with their reads.
fn groups_in_tables(run: &Run) -> Vec<(String, u64)> {
    run.table("strata.tsv")
        .into_iter()
        .skip(1)
        .map(|row| {
            (
                row["stratum"].clone(),
                row["reads"].parse().expect("a number"),
            )
        })
        .collect()
}

/// The indexes of the `most` groups with the most reads; among groups with
/// as many, those that come first.
fn most_reads(groups: &[(String, u64)], most: usize) -> BTreeSet<usize> {
    let mut order: Vec<usize> = (0..groups.len()).collect();
    order.sort_by_key(|&index| std::cmp::Reverse(groups[index].1));
    order.into_iter().take(most).collect()
}

#[test]
fn the_plots_of_a_hundred_groups_are_part_of_the_page_at_most() {
    let directory = work("drawn");
    // 105 groups: the first 37 with more reads than the others, which have
    // about as many each.
    let input = read_groups(&directory, 105, 1_600, |index| {
        if index < 1_050 {
            index % 105
        } else {
            index % 37
        }
    });
    let run = profile("drawn-run", &["-i", &input, "--by", "read-group"]);
    let text = run.text("report.html");
    let document = parse(&text);
    let groups = groups_in_tables(&run);
    assert_eq!(groups.len(), 105);
    let expected: BTreeSet<String> = most_reads(&groups, 100)
        .into_iter()
        .map(|index| format!("template-{}", index + 1))
        .collect();
    let drawn: BTreeSet<String> = document
        .descendants()
        .filter(|node| node.has_tag_name("template"))
        .map(|node| node.attribute("id").expect("an id").to_owned())
        .collect();
    assert_eq!(drawn, expected);

    // Every group has its row; only those drawn have a link to their view.
    let rows: Vec<roxmltree::Node<'_, '_>> = document
        .descendants()
        .filter(|node| node.has_tag_name("tr") && node.attribute("data-name").is_some())
        .collect();
    assert_eq!(rows.len(), 106);
    // The share of a group is of the reads used, not of all records: some
    // of these are left out for their flags.
    let strata = run.table("strata.tsv");
    let used: u64 = strata[0]["reads"].parse().expect("a number");
    let records: serde_json::Value =
        serde_json::from_str(&run.text("damageprofiler-rs.json")).expect("JSON");
    assert!(records["reads"]["records"].as_u64().expect("a number") > used);
    for (row, stratum) in rows.iter().zip(&strata) {
        let reads: u64 = stratum["reads"].parse().expect("a number");
        let cells: Vec<String> = row
            .children()
            .filter(|cell| cell.is_element())
            .map(text_of)
            .collect();
        assert_eq!(cells[1], grouped(reads));
        assert_eq!(cells[2], percent(reads, used));
    }
    for row in &rows[1..] {
        let view = row
            .attribute("data-view")
            .map(|index| format!("template-{index}"));
        let link = row.descendants().any(|node| node.has_tag_name("a"));
        assert_eq!(view.is_some(), link);
        assert_eq!(view.is_some_and(|view| drawn.contains(&view)), link);
    }
    assert!(text.contains("The plots of the 100 with the most reads are part of this page."));
    assert!(text.len() < 5_000_000, "{} bytes", text.len());
}

#[test]
fn a_thousand_groups_are_listed_at_most() {
    let directory = work("listed");
    let input = read_groups(&directory, 1_005, 4_020, |index| index % 1_005);
    let run = profile(
        "listed-run",
        &["-i", &input, "--by", "read-group", "--no-plots"],
    );
    let text = run.text("report.html");
    let document = parse(&text);
    let groups = groups_in_tables(&run);
    assert!(groups.len() > 1_000, "{} groups", groups.len());
    let expected: Vec<&str> = std::iter::once("all")
        .chain(
            most_reads(&groups, 1_000)
                .into_iter()
                .map(|index| groups[index].0.as_str()),
        )
        .collect();
    let listed: Vec<&str> = document
        .descendants()
        .filter_map(|node| node.attribute("data-name"))
        .collect();
    assert_eq!(listed, expected);
    assert!(text.contains("The 1,000 with the most reads are listed here"));
}

#[test]
fn names_and_titles_are_written_as_text() {
    let directory = work("escaped");
    let odd = "a<b>&\"c'd";
    let mut sam = many_reads::header();
    let _ = writeln!(sam, "@RG\tID:{odd}\tSM:s");
    let _ = writeln!(sam, "@RG\tID:plain\tSM:s");
    for (index, line) in many_reads::records(200).iter().enumerate() {
        let group = if index % 2 == 0 { odd } else { "plain" };
        let _ = writeln!(sam, "{line}\tRG:Z:{group}");
    }
    let input = directory.join("odd.sam");
    fs::write(&input, sam).expect("file written");
    let title = "Sample <1> & \"2\" 's";
    let run = profile(
        "escaped-run",
        &[
            "-i",
            &input.to_string_lossy(),
            "--by",
            "read-group",
            "--title",
            title,
        ],
    );
    let text = run.text("report.html");
    let document = parse(&text);
    let h1 = document
        .descendants()
        .find(|node| node.has_tag_name("h1"))
        .expect("a heading");
    assert_eq!(text_of(h1), title);
    let names: Vec<&str> = document
        .descendants()
        .filter_map(|node| node.attribute("data-name"))
        .collect();
    assert!(names.contains(&odd), "{names:?}");
    let heading = document
        .descendants()
        .filter(|node| node.has_tag_name("template"))
        .filter_map(|node| node.children().find(|child| child.has_tag_name("h2")))
        .map(text_of)
        .find(|heading| heading == odd);
    assert!(heading.is_some());
}

#[test]
fn the_options_of_the_plots_draw_the_report_too() {
    let run = profile(
        "options",
        &[
            "-i",
            &fixture("basic.sam"),
            "--no-plots",
            "--ymax",
            "0.1",
            "--plot-positions",
            "10",
            "--title",
            "Ten",
        ],
    );
    assert!(run.stderr().contains("9 files written"), "{}", run.stderr());
    assert!(!run.directory.join("plots").exists());
    let text = run.text("report.html");
    let document = parse(&text);
    let description = document
        .descendants()
        .find(|node| node.attribute("id") == Some("damage-description"))
        .map(text_of)
        .expect("a description of the damage plot");
    assert!(description.contains("positions 1 to 10 "), "{description}");
    assert!(description.ends_with("from 0 to 0.10."), "{description}");
    let rows = document
        .descendants()
        .find(|node| has_class(*node, "damage-table"))
        .expect("a table")
        .descendants()
        .filter(|node| node.has_tag_name("tr"))
        .count();
    assert_eq!(rows, 11);
    assert_eq!(
        text_of(
            document
                .descendants()
                .find(|node| node.has_tag_name("h1"))
                .expect("h1")
        ),
        "Ten"
    );
}

#[test]
fn a_run_without_reads_has_a_report() {
    let run = profile("none", &["-i", &fixture("header_only.sam")]);
    let text = run.text("report.html");
    let document = parse(&text);
    let view = by_id(&document, "view").expect("the view");
    let values: Vec<String> = tiles(view).into_iter().map(|[_, value, _]| value).collect();
    assert_eq!(values, ["0", "–", "–", "–", "–"]);
    assert!(
        view.descendants()
            .filter(|node| node.has_tag_name("text"))
            .any(|node| text_of(node) == "No reads")
    );
}

#[test]
fn no_report_writes_none() {
    let run = profile("no-report", &["-i", &fixture("basic.sam"), "--no-report"]);
    assert!(
        run.stderr().contains("12 files written"),
        "{}",
        run.stderr()
    );
    assert!(!run.directory.join("report.html").exists());
    assert!(run.directory.join("plots/damage.svg").exists());
}
