//! The plots of `legacy`, under the names of DamageProfiler 1.1: three PDF
//! and five SVG files beside the tables of every output folder.
//!
//! The marks of the SVG files are put against the tables of the same run:
//! each point of a damage curve against `5p_freq_misincorporations.txt` and
//! `3p_freq_misincorporations.txt`, each column against `lgdistribution.txt`
//! and the `editDistance.txt` of `--compat fixed`. The PDF files are read
//! for their structure, their pages and their texts. How a plot looks is not
//! tested here; that the names are those of the Java tool is tested in
//! `tests/legacy.rs`, against its recorded runs.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Output;

use assert_cmd::Command;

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

/// The plot area of a damage plot, in pixels from the top: the top of the
/// axis and its 0.
const DAMAGE_TOP: f64 = 124.0;
const BASE: f64 = 364.0;

/// Numbers in the plots have two decimals at most.
const ROUNDING: f64 = 0.005 + 1e-9;

/// The frequency tables have six decimals.
const TABLE_ROUNDING: f64 = 5e-7;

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

    fn bytes(&self, name: &str) -> Vec<u8> {
        fs::read(self.directory.join(name)).unwrap_or_else(|error| {
            panic!("{name}: {error}\n{}", self.stderr());
        })
    }

    fn text(&self, name: &str) -> String {
        String::from_utf8(self.bytes(name)).expect("UTF-8")
    }
}

/// Runs `legacy` with the output in a directory of its own.
fn legacy(test: &str, input: &str, more: &[&str]) -> Run {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("legacy_plots")
        .join(test);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old output removed");
    }
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .arg("legacy")
        .arg("-i")
        .arg(fixture(input))
        .arg("-o")
        .arg(&directory)
        .args(more)
        .output()
        .expect("the command runs");
    Run { output, directory }
}

/// The names of the files of a directory, sorted.
fn names(directory: &Path) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(directory)
        .expect("a directory")
        .map(|entry| {
            entry
                .expect("an entry")
                .file_name()
                .to_string_lossy()
                .into_owned()
        })
        .collect();
    names.sort();
    names
}

// ---------------------------------------------------------------------------
// SVG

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

/// The texts of a document, in order.
fn texts(document: &roxmltree::Document<'_>) -> Vec<String> {
    document
        .descendants()
        .filter(|node| node.has_tag_name("text"))
        .filter_map(|node| node.text())
        .map(str::to_owned)
        .collect()
}

/// The top of the frequency axis, as the description of a damage plot says
/// it: "… on one scale from 0 to 0.4."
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

/// A curve of a damage plot.
#[derive(Debug, Default)]
struct Drawn {
    points: Vec<(f64, f64)>,
    stroke: String,
    width: String,
}

/// The curves of the plot of one end, by name.
fn curves(document: &roxmltree::Document<'_>, clip: &str) -> BTreeMap<String, Drawn> {
    let group = document
        .descendants()
        .find(|node| node.attribute("clip-path") == Some(&format!("url(#{clip})")))
        .expect("the group of the curves");
    let mut curves: BTreeMap<String, Drawn> = BTreeMap::new();
    for mark in group.children().filter(roxmltree::Node::is_element) {
        let name = title_of(mark).expect("a named mark");
        let curve = curves.entry(name).or_default();
        curve.stroke = mark.attribute("stroke").unwrap_or_default().to_owned();
        curve.width = mark
            .attribute("stroke-width")
            .unwrap_or_default()
            .to_owned();
        match mark.tag_name().name() {
            "path" => curve
                .points
                .extend(points_of_path(mark.attribute("d").expect("d"))),
            other => panic!("a {other} among the curves"),
        }
    }
    curves
}

/// A frequency table of the Java tool's layout, by column, position 0
/// first; the 3' table lists them the other way round. The columns of
/// insertions and deletions are named as their curves.
fn frequency_table(text: &str) -> BTreeMap<String, Vec<f64>> {
    let mut lines = text.lines().filter(|line| !line.starts_with('#'));
    let header: Vec<&str> = lines.next().expect("a header").split('\t').collect();
    assert_eq!(header[0], "Pos");
    let mut rows: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    for line in lines {
        let values: Vec<&str> = line.split('\t').collect();
        assert_eq!(values.len(), header.len(), "{line}");
        let position = values[0].parse().expect("a position");
        let values = values[1..]
            .iter()
            .map(|value| value.parse().expect("a frequency"))
            .collect();
        assert!(rows.insert(position, values).is_none(), "{line}");
    }
    assert!(
        rows.keys().copied().eq(0..rows.len()),
        "positions {:?}",
        rows.keys()
    );
    let mut columns: BTreeMap<String, Vec<f64>> = BTreeMap::new();
    for (index, name) in header.iter().enumerate().skip(1) {
        let name = match *name {
            "->ACGT" => "insertions",
            "ACGT>-" => "deletions",
            name => name,
        };
        columns.insert(
            name.to_owned(),
            rows.values().map(|row| row[index - 1]).collect(),
        );
    }
    columns
}

/// Puts the curves of both damage plots against the frequency tables: one
/// point for each of `positions` positions, position 0 at the outer edge, at
/// the height of its frequency on an axis from 0 to `top`. Returns the
/// highest frequency drawn.
fn assert_curves_are_the_tables(run: &Run, folder: &str, positions: usize, top: f64) -> f64 {
    let mut highest: f64 = 0.0;
    for (end, clip, outwards) in [("5p", "five-prime", 1.0), ("3p", "three-prime", -1.0)] {
        let plot = format!(
            "{folder}DamagePlot_{}_prime.svg",
            if end == "5p" { "five" } else { "three" }
        );
        let text = run.text(&plot);
        let document = roxmltree::Document::parse(&text).expect("XML");
        assert!((axis_top(&document) - top).abs() < 1e-9, "{plot}");
        let table =
            frequency_table(&run.text(&format!("{folder}{end}_freq_misincorporations.txt")));
        assert_eq!(table.len(), 14, "{end}: {:?}", table.keys());
        let mut drawn = curves(&document, clip);
        let tolerance = ROUNDING + TABLE_ROUNDING * (BASE - DAMAGE_TOP) / top;
        for (name, values) in &table {
            let mut curve = drawn.remove(name).unwrap_or_default();
            // Position 0 at the outer edge: leftmost at the 5' end, rightmost
            // at the 3' end.
            curve
                .points
                .sort_by(|a, b| (outwards * a.0).total_cmp(&(outwards * b.0)));
            assert_eq!(curve.points.len(), positions, "{end} {name}");
            for (position, ((_, y), frequency)) in curve.points.iter().zip(values).enumerate() {
                let expected = BASE - frequency / top * (BASE - DAMAGE_TOP);
                assert!(
                    (y - expected).abs() <= tolerance,
                    "{end} {name} position {position}: {y} for {frequency}"
                );
                highest = highest.max(*frequency);
            }
        }
        assert!(
            drawn.is_empty(),
            "{end}: curves not in the table: {drawn:?}"
        );
    }
    highest
}

/// The columns of a histogram: the panel, if the plot has several, the
/// value and the reads their titles name, and the height of each.
fn columns(text: &str) -> Vec<(Option<String>, u32, u64, f64)> {
    let document = roxmltree::Document::parse(text).expect("XML");
    document
        .descendants()
        .filter(|node| node.has_tag_name("path"))
        .map(|node| {
            let title = title_of(node).expect("a title");
            let (column, reads) = title.split_once(": ").expect("value: reads");
            let (panel, value) = match column.split_once(", ") {
                Some((panel, value)) => (Some(panel.to_owned()), value),
                None => (None, column),
            };
            let reads = reads
                .trim_end_matches(" reads")
                .trim_end_matches(" read")
                .replace(',', "");
            let points = points_of_path(node.attribute("d").expect("d"));
            let lowest = points.iter().map(|point| point.1).fold(f64::MIN, f64::max);
            let highest = points.iter().map(|point| point.1).fold(f64::MAX, f64::min);
            (
                panel,
                value.parse().expect("a value"),
                reads.parse().expect("a number of reads"),
                lowest - highest,
            )
        })
        .collect()
}

/// Puts the columns of a histogram against counts by panel: a column for each
/// count above 0, in order, and all of a height in proportion to their reads.
fn assert_columns_are(text: &str, counts: &BTreeMap<Option<String>, BTreeMap<u32, u64>>) {
    let columns = columns(text);
    let mut named: BTreeMap<Option<String>, BTreeMap<u32, u64>> = BTreeMap::new();
    for (panel, value, reads, _) in &columns {
        let previous = named
            .entry(panel.clone())
            .or_default()
            .insert(*value, *reads);
        assert!(previous.is_none(), "{panel:?} {value} twice");
    }
    let expected: BTreeMap<Option<String>, BTreeMap<u32, u64>> = counts
        .iter()
        .map(|(panel, counts)| {
            let counts = counts
                .iter()
                .filter(|&(_, &count)| count > 0)
                .map(|(&value, &count)| (value, count))
                .collect();
            (panel.clone(), counts)
        })
        .filter(|(_, counts): &(_, BTreeMap<u32, u64>)| !counts.is_empty())
        .collect();
    assert_eq!(named, expected);
    let (_, _, most, tallest) = columns
        .iter()
        .max_by_key(|column| column.2)
        .expect("a column");
    for (panel, value, reads, height) in &columns {
        let expected = tallest * *reads as f64 / *most as f64;
        assert!(
            (height - expected).abs() <= 2.0 * ROUNDING,
            "{panel:?} {value}: {height} high for {reads} reads, {expected} expected"
        );
    }
}

/// The lengths of `lgdistribution.txt` by strand.
fn length_table(text: &str) -> BTreeMap<String, BTreeMap<u32, u64>> {
    let mut lengths: BTreeMap<String, BTreeMap<u32, u64>> = BTreeMap::new();
    for line in text.lines().filter(|line| !line.starts_with('#')).skip(1) {
        let fields: Vec<&str> = line.split('\t').collect();
        let previous = lengths.entry(fields[0].to_owned()).or_default().insert(
            fields[1].parse().expect("a length"),
            fields[2].parse().expect("a count"),
        );
        assert!(previous.is_none(), "{line}");
    }
    lengths
}

// ---------------------------------------------------------------------------
// PDF

/// What a PDF file of this tool holds.
#[derive(Debug)]
struct Pdf {
    /// Width and height of each page.
    pages: Vec<(f64, f64)>,
    /// The texts of each page, as Latin-1.
    texts: Vec<Vec<String>>,
    /// The dictionary of the document information.
    info: String,
}

fn find(haystack: &[u8], needle: &[u8], from: usize) -> Option<usize> {
    haystack[from..]
        .windows(needle.len())
        .position(|window| window == needle)
        .map(|at| at + from)
}

/// The decimal number at the start of `bytes`, and what follows it.
fn number(bytes: &[u8]) -> (usize, &[u8]) {
    let digits = bytes
        .iter()
        .take_while(|byte| byte.is_ascii_digit())
        .count();
    assert!(
        digits > 0,
        "a number at {:?}",
        String::from_utf8_lossy(&bytes[..bytes.len().min(20)])
    );
    let value = std::str::from_utf8(&bytes[..digits])
        .expect("digits")
        .parse()
        .expect("a number");
    (value, &bytes[digits..])
}

/// The strings shown with `Tj` in a content stream, decoded as Latin-1,
/// which agrees with WinAnsiEncoding on the characters this tool writes.
fn shown(content: &[u8]) -> Vec<String> {
    let mut texts = Vec::new();
    let mut rest = content;
    while let Some(start) = rest.iter().position(|&byte| byte == b'(') {
        let mut text = String::new();
        let mut index = start + 1;
        loop {
            match rest[index] {
                b')' => break,
                b'\\' => {
                    index += 1;
                    if rest[index].is_ascii_digit() {
                        let octal = std::str::from_utf8(&rest[index..index + 3]).expect("octal");
                        text.push(char::from(u8::from_str_radix(octal, 8).expect("octal")));
                        index += 2;
                    } else {
                        text.push(char::from(rest[index]));
                    }
                }
                byte => text.push(char::from(byte)),
            }
            index += 1;
        }
        assert!(rest[index + 1..].starts_with(b" Tj"), "a string not shown");
        texts.push(text);
        rest = &rest[index + 1..];
    }
    texts
}

/// Reads a PDF file as this tool writes it, and checks its structure: the
/// header, the table of the objects and where each starts, the length of
/// each stream, the trailer, the fonts and the pages.
fn pdf(bytes: &[u8]) -> Pdf {
    assert!(bytes.starts_with(b"%PDF-1.4\n%"), "header");
    assert!(bytes.ends_with(b"%%EOF\n"), "end");
    let at = find(bytes, b"\nstartxref\n", 0).expect("startxref") + 11;
    let (xref, _) = number(&bytes[at..]);
    assert!(bytes[xref..].starts_with(b"xref\n0 "), "xref at {xref}");
    let (count, rest) = number(&bytes[xref + 7..]);
    assert!(rest.starts_with(b"\n0000000000 65535 f \n"));
    let entries = &rest[21..];
    let mut objects: Vec<&[u8]> = vec![b""];
    for index in 1..count {
        let entry = &entries[(index - 1) * 20..index * 20];
        assert!(entry.ends_with(b" 00000 n \n"), "entry {index}");
        let (offset, _) = number(entry);
        let start = format!("{index} 0 obj\n");
        assert!(
            bytes[offset..].starts_with(start.as_bytes()),
            "object {index} at {offset}"
        );
        let end = find(bytes, b"\nendobj\n", offset).expect("endobj");
        objects.push(&bytes[offset + start.len()..end]);
    }
    let trailer = &entries[(count - 1) * 20..];
    assert!(
        trailer.starts_with(
            format!(
                "trailer\n<< /Size {count} /Root 1 0 R /Info 3 0 R >>\nstartxref\n{xref}\n%%EOF\n"
            )
            .as_bytes()
        ),
        "trailer"
    );
    let text = |index: usize| String::from_utf8_lossy(objects[index]).into_owned();
    assert_eq!(text(1), "<< /Type /Catalog /Pages 2 0 R >>");
    assert_eq!(
        text(4),
        "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>"
    );
    assert_eq!(
        text(5),
        "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>"
    );

    // Each page and its contents, in the order of the page tree.
    let tree = text(2);
    let (kids, count) = tree
        .strip_prefix("<< /Type /Pages /Kids [")
        .and_then(|rest| rest.split_once("] /Count "))
        .expect("a page tree");
    let kids: Vec<usize> = kids
        .split(" 0 R")
        .map(str::trim)
        .filter(|kid| !kid.is_empty())
        .map(|kid| kid.parse().expect("an object number"))
        .collect();
    assert_eq!(count, format!("{} >>", kids.len()));
    let mut pages = Vec::new();
    let mut texts = Vec::new();
    for kid in kids {
        let page = text(kid);
        let (size, contents) = page
            .strip_prefix("<< /Type /Page /Parent 2 0 R /MediaBox [0 0 ")
            .and_then(|rest| {
                rest.split_once("] /Resources << /Font << /F1 4 0 R /F2 5 0 R >> >> /Contents ")
            })
            .expect("a page");
        let (width, height) = size.split_once(' ').expect("width and height");
        pages.push((
            width.parse().expect("a width"),
            height.parse().expect("a height"),
        ));
        let contents: usize = contents
            .strip_suffix(" 0 R >>")
            .expect("the contents")
            .parse()
            .expect("an object number");
        let stream = objects[contents];
        let (length, rest) = number(stream.strip_prefix(b"<< /Length ").expect("a stream"));
        let rest = rest.strip_prefix(b" >>\nstream\n").expect("stream");
        assert_eq!(
            rest.len(),
            length + b"\nendstream".len(),
            "length of {contents}"
        );
        assert!(rest.ends_with(b"\nendstream"));
        texts.push(shown(&rest[..length]));
    }
    Pdf {
        pages,
        texts,
        info: text(3),
    }
}

/// The texts of all pages of a PDF file.
fn all_texts(pdf: &Pdf) -> Vec<&str> {
    pdf.texts.iter().flatten().map(String::as_str).collect()
}

// ---------------------------------------------------------------------------
// Tests

#[test]
fn eight_plots_beside_the_tables() {
    let run = legacy("eight", "basic.sam", &[]);
    assert!(run.output.status.success(), "{}", run.stderr());
    let found = names(&run.directory);
    for plot in PLOTS {
        assert!(found.iter().any(|name| name == plot), "{plot} in {found:?}");
    }
    assert_eq!(found.len(), 18, "{found:?}");

    // 60 reads of 60 records, all of them used.
    let subtitle = "60 reads used, 100.0 % of 60 records";
    let directory = run.directory.to_string_lossy().into_owned();
    for plot in PLOTS {
        let bytes = run.bytes(plot);
        // A name of the input, of a path or a time does not get into the
        // plots, so they are the same wherever they are drawn.
        assert!(
            !String::from_utf8_lossy(&bytes).contains(&directory),
            "{plot}"
        );
        if plot.ends_with(".svg") {
            let text = String::from_utf8(bytes).expect("UTF-8");
            let document = roxmltree::Document::parse(&text).unwrap_or_else(|error| {
                panic!("{plot}: {error}");
            });
            let svg = document.root_element();
            assert_eq!(
                svg.tag_name().namespace(),
                Some("http://www.w3.org/2000/svg")
            );
            assert_eq!(title_of(svg).as_deref(), Some("basic"), "{plot}");
            assert!(!description(&document).is_empty(), "{plot}");
            let texts = texts(&document);
            assert_eq!(texts[0], "basic", "{plot}");
            assert_eq!(texts[1], subtitle, "{plot}");
        }
    }

    // The PDF files have a page of each plot, of its size.
    for (plot, pages) in [
        ("DamagePlot.pdf", &[(720.0, 420.0)][..]),
        ("Length_plot.pdf", &[(720.0, 420.0), (720.0, 524.0)]),
        ("edit_distance.pdf", &[(720.0, 420.0)]),
    ] {
        let pdf = pdf(&run.bytes(plot));
        assert_eq!(pdf.pages, pages, "{plot}");
        assert_eq!(
            pdf.info, "<< /Title (basic) /Producer (damageprofiler-rs) >>",
            "{plot}"
        );
        for page in &pdf.texts {
            assert_eq!(page[0], "basic", "{plot}");
            assert_eq!(page[1], subtitle, "{plot}");
        }
    }
    let damage = pdf(&run.bytes("DamagePlot.pdf"));
    for text in ["5' end", "3' end", "C>T", "G>A", "insertions", "deletions"] {
        assert!(all_texts(&damage).contains(&text), "{text}");
    }
    let lengths = pdf(&run.bytes("Length_plot.pdf"));
    for text in ["+ strand", "- strand"] {
        assert!(lengths.texts[1].iter().any(|shown| shown == text), "{text}");
    }
}

#[test]
fn the_share_of_used_reads_is_of_all_records() {
    // Some records of the file are unmapped, secondary or otherwise not used.
    let run = legacy("share", "flags.sam", &[]);
    assert!(run.output.status.success(), "{}", run.stderr());
    let records = fs::read_to_string(fixture("flags.sam"))
        .expect("the fixture")
        .lines()
        .filter(|line| !line.starts_with('@') && !line.is_empty())
        .count();
    let used: u64 = length_table(&run.text("lgdistribution.txt"))
        .values()
        .flat_map(BTreeMap::values)
        .sum();
    assert!(used < records as u64, "{used} of {records}");
    let text = run.text("Length_plot_combined_data.svg");
    let document = roxmltree::Document::parse(&text).expect("XML");
    let reads = if used == 1 { "read" } else { "reads" };
    assert_eq!(
        texts(&document)[1],
        format!(
            "{used} {reads} used, {:.1} % of {records} records",
            used as f64 * 100.0 / records as f64
        )
    );
}

#[test]
fn damage_curves_are_the_frequency_tables() {
    for input in ["basic.sam", "indels.sam"] {
        let run = legacy(&format!("curves-{input}"), input, &[]);
        assert!(run.output.status.success(), "{}", run.stderr());
        // DamageProfiler's axis goes to 0.4 unless told otherwise.
        let highest = assert_curves_are_the_tables(&run, "", 25, 0.4);
        assert!(highest > 0.0, "{input}");
    }
    // Insertions are drawn where there are some, at both ends. Deleted bases
    // are not counted in this mode (D-06): their curve is at 0, as in the
    // tables.
    let run = legacy("curves-indels.sam", "indels.sam", &[]);
    for end in ["5p", "3p"] {
        let table = frequency_table(&run.text(&format!("{end}_freq_misincorporations.txt")));
        assert!(
            table["insertions"].iter().any(|&value| value > 0.0),
            "{end}"
        );
    }
}

#[test]
fn yaxis_dp_max_sets_or_fits_the_axis() {
    let run = legacy("top", "basic.sam", &["-yaxis_dp_max", "0.3"]);
    assert!(run.output.status.success(), "{}", run.stderr());
    assert_curves_are_the_tables(&run, "", 25, 0.3);

    // Below the frequencies: the curves leave the plot area and are cut off
    // at its edge, and are still where the frequencies put them.
    let run = legacy("low", "basic.sam", &["-yaxis_dp_max", "0.0001"]);
    assert!(run.output.status.success(), "{}", run.stderr());
    assert_curves_are_the_tables(&run, "", 25, 0.0001);

    // 0 fits the axis to the highest frequency.
    let run = legacy("fit", "basic.sam", &["-yaxis_dp_max", "0"]);
    assert!(run.output.status.success(), "{}", run.stderr());
    let text = run.text("DamagePlot_five_prime.svg");
    let top = axis_top(&roxmltree::Document::parse(&text).expect("XML"));
    let highest = assert_curves_are_the_tables(&run, "", 25, top);
    assert!(
        highest <= top && top < 2.0 * highest,
        "{highest} on an axis to {top}"
    );

    // As many positions as -t counts.
    let run = legacy("threshold", "basic.sam", &["-t", "10"]);
    assert!(run.output.status.success(), "{}", run.stderr());
    assert_curves_are_the_tables(&run, "", 10, 0.4);
}

#[test]
fn columns_are_the_lengths_and_edit_distances() {
    let run = legacy("columns", "basic.sam", &[]);
    assert!(run.output.status.success(), "{}", run.stderr());
    let lengths = length_table(&run.text("lgdistribution.txt"));
    assert_eq!(lengths.keys().collect::<Vec<_>>(), ["+", "-"]);
    let mut both = BTreeMap::new();
    for counts in lengths.values() {
        for (&length, &count) in counts {
            *both.entry(length).or_insert(0) += count;
        }
    }
    assert_columns_are(
        &run.text("Length_plot_combined_data.svg"),
        &BTreeMap::from([(None, both)]),
    );
    assert_columns_are(
        &run.text("Length_plot_forward_reverse_separated.svg"),
        &BTreeMap::from([
            (Some("+ strand".to_owned()), lengths["+"].clone()),
            (Some("- strand".to_owned()), lengths["-"].clone()),
        ]),
    );

    // The edit distances are those the corrected table has (D-01). The
    // modes count the same, so their plots are the same.
    let fixed = legacy("columns-fixed", "basic.sam", &["--compat", "fixed"]);
    assert!(fixed.output.status.success(), "{}", fixed.stderr());
    let distances: BTreeMap<u32, u64> = fixed
        .text("editDistance.txt")
        .lines()
        .skip(2)
        .map(|line| {
            let (distance, count) = line.split_once('\t').expect("two columns");
            let distance = distance.strip_suffix(".0").expect("a whole number");
            (
                distance.parse().expect("a distance"),
                count.parse().expect("a count"),
            )
        })
        .collect();
    assert!(distances.values().filter(|&&count| count > 0).count() > 1);
    assert_columns_are(
        &run.text("edit_distance.svg"),
        &BTreeMap::from([(None, distances)]),
    );
    for plot in PLOTS {
        assert!(run.bytes(plot) == fixed.bytes(plot), "{plot}");
    }
}

#[test]
fn title_colours_and_sslib_are_drawn() {
    let title = "Größe (1) & <2>";
    let run = legacy(
        "options",
        "basic.sam",
        &[
            "-title",
            title,
            "-sslib",
            "-color_c_t",
            "DarkRed",
            "-color_g_a",
            "#123456",
            "-color_insertions",
            "0a0B0c",
            "-color_deletions",
            "#abc",
            "-color_other",
            "grey",
        ],
    );
    assert!(run.output.status.success(), "{}", run.stderr());
    for plot in PLOTS.iter().filter(|plot| plot.ends_with(".svg")) {
        let text = run.text(plot);
        let document = roxmltree::Document::parse(&text).expect("XML");
        assert_eq!(title_of(document.root_element()).as_deref(), Some(title));
        assert_eq!(texts(&document)[0], title, "{plot}");
    }
    for plot in PLOTS.iter().filter(|plot| plot.ends_with(".pdf")) {
        let pdf = pdf(&run.bytes(plot));
        // Not ASCII: UTF-16 in the document information, WinAnsiEncoding on
        // the page.
        let utf16: String = std::iter::once('\u{feff}')
            .chain(title.chars())
            .collect::<String>()
            .encode_utf16()
            .map(|unit| format!("{unit:04X}"))
            .collect();
        assert_eq!(
            pdf.info,
            format!("<< /Title <{utf16}> /Producer (damageprofiler-rs) >>"),
            "{plot}"
        );
        assert_eq!(pdf.texts[0][0], title, "{plot}");
    }

    let expected = [
        ("C>T", "#8b0000", "2"),
        ("G>A", "#123456", "1"),
        ("insertions", "#0a0b0c", "1.5"),
        ("deletions", "#aabbcc", "1.5"),
        ("A>C", "#808080", "1"),
        ("T>G", "#808080", "1"),
    ];
    for (plot, clip) in [
        ("DamagePlot_five_prime.svg", "five-prime"),
        ("DamagePlot_three_prime.svg", "three-prime"),
    ] {
        let text = run.text(plot);
        let drawn = curves(&roxmltree::Document::parse(&text).expect("XML"), clip);
        for (name, stroke, width) in expected {
            assert_eq!(
                (drawn[name].stroke.as_str(), drawn[name].width.as_str()),
                (stroke, width),
                "{plot} {name}"
            );
        }
    }

    // Without -sslib, G>A is as thick as C>T, and the colours are
    // DamageProfiler's.
    let run = legacy("defaults", "basic.sam", &[]);
    let text = run.text("DamagePlot_five_prime.svg");
    let drawn = curves(
        &roxmltree::Document::parse(&text).expect("XML"),
        "five-prime",
    );
    for (name, stroke, width) in [
        ("C>T", "#ff0000", "2"),
        ("G>A", "#0000ff", "2"),
        ("insertions", "#ff00ff", "1.5"),
        ("deletions", "#008000", "1.5"),
        ("C>A", "#808080", "1"),
    ] {
        assert_eq!(
            (drawn[name].stroke.as_str(), drawn[name].width.as_str()),
            (stroke, width),
            "{name}"
        );
    }
}

#[test]
fn plot_options_that_are_no_plot_options_are_usage_errors() {
    for (test, more, says) in [
        (
            "rgb",
            &["-color_c_t", "rgb(255,0,0)"][..],
            "option -color_c_t: `rgb(255,0,0)` is not a colour",
        ),
        (
            "five-digits",
            &["-color_other", "#12345"],
            "option -color_other: `#12345` is not a colour",
        ),
        (
            "0x",
            &["-color_g_a", "0xff0000"],
            "option -color_g_a: `0xff0000` is not a colour",
        ),
        (
            "transparent",
            &["-color_deletions", "transparent"],
            "option -color_deletions: `transparent` is not a colour",
        ),
        (
            "empty",
            &["-color_insertions", ""],
            "option -color_insertions: `` is not a colour",
        ),
        (
            "negative",
            &["-yaxis_dp_max", "-0.1"],
            "option -yaxis_dp_max: `-0.1` is not a number of 0 or more",
        ),
        (
            "nan",
            &["-yaxis_dp_max", "NaN"],
            "option -yaxis_dp_max: `NaN` is not a number of 0 or more",
        ),
        (
            "infinite",
            &["-yaxis_dp_max", "inf"],
            "option -yaxis_dp_max: `inf` is not a number of 0 or more",
        ),
        (
            "text",
            &["-yaxis_dp_max", "high"],
            "option -yaxis_dp_max: `high` is not a number of 0 or more",
        ),
    ] {
        let run = legacy(&format!("usage-{test}"), "basic.sam", more);
        assert_eq!(
            run.output.status.code(),
            Some(1),
            "{test}: {}",
            run.stderr()
        );
        assert!(run.stderr().contains(says), "{test}: {}", run.stderr());
        assert!(!run.directory.exists(), "{test}: output written");
    }
}

#[test]
fn every_species_folder_has_the_plots_of_its_reads() {
    let run = legacy("species", "prefix_refs.sam", &["-s", "ref10,ref1"]);
    assert!(run.output.status.success(), "{}", run.stderr());
    let outside: Vec<String> = names(&run.directory)
        .into_iter()
        .filter(|name| name.ends_with(".svg") || name.ends_with(".pdf"))
        .collect();
    assert_eq!(
        outside,
        ["prefix_refs.sam_summary.pdf"],
        "plots outside the species folders"
    );
    let records = fs::read_to_string(fixture("prefix_refs.sam"))
        .expect("the fixture")
        .lines()
        .filter(|line| !line.starts_with('@') && !line.is_empty())
        .count();
    for species in ["ref1", "ref10"] {
        let folder = format!("{species}/");
        let found = names(&run.directory.join(species));
        for plot in PLOTS {
            assert!(found.iter().any(|name| name == plot), "{species}: {plot}");
        }
        assert_curves_are_the_tables(&run, &folder, 25, 0.4);
        let lengths = length_table(&run.text(&format!("{folder}lgdistribution.txt")));
        let mut both = BTreeMap::new();
        for counts in lengths.values() {
            for (&length, &count) in counts {
                *both.entry(length).or_insert(0) += count;
            }
        }
        let used: u64 = both.values().sum();
        let text = run.text(&format!("{folder}Length_plot_combined_data.svg"));
        assert_columns_are(&text, &BTreeMap::from([(None, both)]));
        let document = roxmltree::Document::parse(&text).expect("XML");
        let reads = if used == 1 { "read" } else { "reads" };
        assert_eq!(
            texts(&document)[1],
            format!(
                "{used} {reads} on {species} used, {:.1} % of {records} records",
                used as f64 * 100.0 / records as f64
            )
        );
    }
}

// ---------------------------------------------------------------------------
// The summary of several species

/// The page size of the summary.
const SUMMARY_PAGE: (f64, f64) = (1440.0, 920.0);

/// The texts above the rows of an overview page: title, sample, a note and
/// the five column headers.
const OVERVIEW_HEAD: usize = 8;

/// The reference bases at the first position of one end, over both
/// strands, from `misincorporation.txt`.
fn first_bases(text: &str, end: &str, base: &str) -> f64 {
    let mut lines = text.lines().filter(|line| !line.starts_with('#'));
    let header: Vec<&str> = lines.next().expect("a header").split('\t').collect();
    let column = |name: &str| {
        header
            .iter()
            .position(|title| *title == name)
            .unwrap_or_else(|| panic!("no column {name}"))
    };
    let (ends, positions, bases) = (column("End"), column("Pos"), column(base));
    lines
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .filter(|values| values[ends] == end && values[positions] == "1")
        .map(|values| values[bases].parse::<f64>().expect("a count"))
        .sum()
}

/// The reads used in a folder, from its `lgdistribution.txt`.
fn used_in(run: &Run, folder: &str) -> u64 {
    length_table(&run.text(&format!("{folder}/lgdistribution.txt")))
        .values()
        .flat_map(BTreeMap::values)
        .sum()
}

/// The rows of the overview, of its first `pages` pages: reads used, share
/// of the records, C>T, G>A and name.
fn overview_rows(summary: &Pdf, pages: usize) -> Vec<Vec<String>> {
    summary.texts[..pages]
        .iter()
        .flat_map(|page| {
            assert_eq!(
                page[3..OVERVIEW_HEAD],
                [
                    "Reads used",
                    "Of the records",
                    "C>T, first base at the 5' end",
                    "G>A, last base at the 3' end",
                    "Reference sequence"
                ]
            );
            assert_eq!((page.len() - OVERVIEW_HEAD) % 5, 0, "{page:?}");
            page[OVERVIEW_HEAD..].chunks(5).map(<[String]>::to_vec)
        })
        .collect()
}

/// Puts a row of the overview and the page of a reference sequence against
/// the tables and plots of its folder.
fn assert_summary_is_the_folder(run: &Run, row: &[String], page: &[String], records: u64) {
    let name = &row[4];
    let used = used_in(run, name);
    assert_eq!(row[0], used.to_string(), "{name}");
    let share = format!("{:.1}", used as f64 * 100.0 / records as f64);
    assert_eq!(row[1], format!("{share} %"), "{name}");
    let bases = run.text(&format!("{name}/misincorporation.txt"));
    for (column, end, table, base, substitution) in [
        (2, "5p", "5p_freq_misincorporations.txt", "C", "C>T"),
        (3, "3p", "3p_freq_misincorporations.txt", "G", "G>A"),
    ] {
        let shown = &row[column];
        if first_bases(&bases, end, base) == 0.0 {
            assert_eq!(shown, "-", "{name} {substitution}");
        } else {
            let table = frequency_table(&run.text(&format!("{name}/{table}")))[substitution][0];
            assert_eq!(
                shown.split_once('.').map(|(_, decimals)| decimals.len()),
                Some(3),
                "{name} {substitution}: {shown}"
            );
            let shown: f64 = shown.parse().expect("a frequency");
            assert!(
                (shown - table).abs() <= 0.0005 + TABLE_ROUNDING,
                "{name} {substitution}: {shown} for {table}"
            );
        }
    }

    // The page: its name and reads, then the 5' and 3' damage, the edit
    // distances and the lengths of both strands, as in the folder.
    let reads = if used == 1 { "read" } else { "reads" };
    let mut expected = vec![
        format!("Results for {name}"),
        format!("{used} {reads} used, {share} % of {records} records"),
    ];
    for plot in ["DamagePlot_five_prime.svg", "DamagePlot_three_prime.svg"] {
        let text = run.text(&format!("{name}/{plot}"));
        expected.extend(texts(&roxmltree::Document::parse(&text).expect("XML")));
    }
    for plot in ["edit_distance.pdf", "Length_plot.pdf"] {
        expected.extend(pdf(&run.bytes(&format!("{name}/{plot}"))).texts[0].clone());
    }
    assert_eq!(page, expected, "{name}");
}

#[test]
fn several_species_have_a_summary_of_their_folders() {
    let run = legacy("summary", "prefix_refs.sam", &["-s", "ref10,ref1"]);
    assert!(run.output.status.success(), "{}", run.stderr());
    assert!(
        run.stderr()
            .contains("summary of 2 reference sequences written to "),
        "{}",
        run.stderr()
    );
    let summary = pdf(&run.bytes("prefix_refs.sam_summary.pdf"));
    assert_eq!(summary.pages, [SUMMARY_PAGE; 3]);
    assert_eq!(
        summary.info,
        "<< /Title (Summary of damage patterns, prefix_refs.sam) /Producer (damageprofiler-rs) >>"
    );
    assert_eq!(
        summary.texts[0][..3],
        [
            "Summary of damage patterns",
            "prefix_refs.sam",
            "2 reference sequences, each with a page of plots after this one"
        ]
    );
    // In the order of the list, not of the header.
    let rows = overview_rows(&summary, 1);
    let names: Vec<&str> = rows.iter().map(|row| row[4].as_str()).collect();
    assert_eq!(names, ["ref10", "ref1"]);
    for (row, page) in rows.iter().zip(&summary.texts[1..]) {
        assert_summary_is_the_folder(&run, row, page, 10);
    }
    // Both kinds of first base: ref10 has a C at the 5' end, ref1 no G at
    // the 3' end.
    assert_ne!(rows[0][2], "-");
    assert_eq!(rows[1][3], "-");

    // The plots of the folders are those of a run of one name.
    let alone = legacy("summary-alone", "prefix_refs.sam", &["-s", "ref1"]);
    assert!(alone.output.status.success(), "{}", alone.stderr());
    for plot in PLOTS {
        assert_eq!(
            run.bytes(&format!("ref1/{plot}")),
            alone.bytes(&format!("ref1/{plot}")),
            "{plot}"
        );
    }
}

#[test]
fn one_name_has_no_summary() {
    let species_file = Path::new(env!("CARGO_TARGET_TMPDIR")).join("legacy_plots/one_species.txt");
    fs::create_dir_all(species_file.parent().expect("a folder")).expect("a folder");
    fs::write(&species_file, "ref1\n").expect("a species file");
    let species_file = species_file.to_string_lossy();
    for (test, input, more) in [
        ("one-name", "prefix_refs.sam", &["-s", "ref1"][..]),
        ("one-line", "two_refs.sam", &["-sf", &species_file]),
        ("no-names", "prefix_refs.sam", &[]),
    ] {
        let run = legacy(test, input, more);
        assert!(run.output.status.success(), "{test}: {}", run.stderr());
        assert!(
            names(&run.directory)
                .iter()
                .all(|name| !name.ends_with("_summary.pdf")),
            "{test}"
        );
        assert!(!run.stderr().contains("summary of"), "{test}");
    }
}

#[test]
fn the_summary_follows_the_species_file() {
    let run = legacy(
        "summary-file",
        "two_refs.sam",
        &["-sf", &fixture("species.txt").to_string_lossy()],
    );
    assert!(run.output.status.success(), "{}", run.stderr());
    let summary = pdf(&run.bytes("two_refs.sam_summary.pdf"));
    assert_eq!(summary.pages, [SUMMARY_PAGE; 3]);
    let rows = overview_rows(&summary, 1);
    let names: Vec<&str> = rows.iter().map(|row| row[4].as_str()).collect();
    assert_eq!(names, ["ref1", "gi|15826865|ref|NC_002677.1|"]);
    for (row, page) in rows.iter().zip(&summary.texts[1..]) {
        assert_summary_is_the_folder(&run, row, page, 10);
    }
}

/// A name without reads has a row and a page of zeros; a name given twice
/// has one of each. The reads of `basic.sam` are damaged at both ends.
#[test]
fn every_name_has_one_page() {
    let run = legacy("summary-absent", "basic.sam", &["-s", "ref1,absent,ref1"]);
    assert!(run.output.status.success(), "{}", run.stderr());
    assert!(
        run.stderr()
            .contains("summary of 2 reference sequences written to "),
        "{}",
        run.stderr()
    );
    let summary = pdf(&run.bytes("basic.sam_summary.pdf"));
    assert_eq!(summary.pages, [SUMMARY_PAGE; 3]);
    let rows = overview_rows(&summary, 1);
    assert_eq!(rows[1], ["0", "0.0 %", "-", "-", "absent"]);
    assert_eq!(rows[0][4], "ref1");
    for (row, page) in rows.iter().zip(&summary.texts[1..]) {
        assert_summary_is_the_folder(&run, row, page, 60);
    }
    for column in [2, 3] {
        let frequency: f64 = rows[0][column].parse().expect("a frequency");
        assert!(frequency > 0.1, "{:?}", rows[0]);
    }
    assert_eq!(summary.texts[2][1], "0 reads used, 0.0 % of 60 records");

    // Two names, as DamageProfiler 1.1 counts them: a summary of one.
    let twice = legacy("summary-twice", "basic.sam", &["-s", "ref1,ref1"]);
    assert!(twice.output.status.success(), "{}", twice.stderr());
    let summary = pdf(&twice.bytes("basic.sam_summary.pdf"));
    assert_eq!(summary.pages, [SUMMARY_PAGE; 2]);
    assert_eq!(overview_rows(&summary, 1), rows[..1]);
}

/// The overview takes as many pages as its rows need, 28 rows to a page.
#[test]
fn many_names_have_an_overview_of_several_pages() {
    let mut names = vec!["ref10".to_owned(), "ref1".to_owned()];
    names.extend((3..=30).map(|index| format!("absent{index:02}")));
    let run = legacy("summary-many", "prefix_refs.sam", &["-s", &names.join(",")]);
    assert!(run.output.status.success(), "{}", run.stderr());
    let summary = pdf(&run.bytes("prefix_refs.sam_summary.pdf"));
    assert_eq!(summary.pages, [SUMMARY_PAGE; 32]);
    for (page, of) in [(0, 1), (1, 2)] {
        assert_eq!(
            summary.texts[page][2],
            format!(
                "30 reference sequences, each with a page of plots after these 2; page {of} of the list"
            )
        );
    }
    assert_eq!(
        summary.texts[0].len(),
        OVERVIEW_HEAD + 28 * 5,
        "28 rows on the first page"
    );
    let rows = overview_rows(&summary, 2);
    let listed: Vec<&str> = rows.iter().map(|row| row[4].as_str()).collect();
    assert_eq!(listed, names);
    for (row, page) in rows.iter().zip(&summary.texts[2..]) {
        assert_summary_is_the_folder(&run, row, page, 10);
    }
}
