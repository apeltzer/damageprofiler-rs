//! The summary file of `profile`, `damageprofiler-rs.json`, against its
//! published schema and against the tables whose numbers it repeats.
//!
//! The schema is `schema/damageprofiler-rs-<version>.schema.json` in the
//! repository. It refuses every key that it does not describe, so a file that
//! fits it has no key that the schema and `docs/profile-output.md` do not
//! name.

#[path = "../../damageprofiler-core/tests/common/many_reads.rs"]
mod many_reads;

use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use assert_cmd::Command;
use damageprofiler_core::profile::FORMAT_VERSION;
use serde_json::{Value, json};

fn repository() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

fn schema_path() -> PathBuf {
    repository()
        .join("schema")
        .join(format!("damageprofiler-rs-{FORMAT_VERSION}.schema.json"))
}

fn schema() -> Value {
    let path = schema_path();
    let text =
        fs::read_to_string(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()));
    serde_json::from_str(&text).expect("the schema is JSON")
}

fn validator() -> jsonschema::Validator {
    jsonschema::draft202012::new(&schema()).expect("the schema compiles")
}

/// What does not fit, one line for each place.
fn errors(validator: &jsonschema::Validator, document: &Value) -> Vec<String> {
    validator
        .iter_errors(document)
        .map(|error| format!("{}: {error}", error.instance_path()))
        .collect()
}

fn work(test: &str) -> PathBuf {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("summary_file")
        .join(test);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old output removed");
    }
    fs::create_dir_all(&directory).expect("directory made");
    directory
}

/// One finished run of `profile`.
struct Run {
    name: String,
    directory: PathBuf,
}

impl Run {
    fn text(&self, file: &str) -> String {
        fs::read_to_string(self.directory.join(file))
            .unwrap_or_else(|error| panic!("{}: {file}: {error}", self.name))
    }

    fn json(&self) -> Value {
        serde_json::from_str(&self.text("damageprofiler-rs.json")).expect("valid JSON")
    }
}

/// Runs `profile` with `args` and the output in `directory`; `None` if it
/// ended with an error.
fn profile(name: String, args: &[String], directory: PathBuf) -> Option<Run> {
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .arg("profile")
        .args(args)
        .arg("-o")
        .arg(&directory)
        .output()
        .expect("the command runs");
    output.status.success().then_some(Run { name, directory })
}

/// Generated reads with read groups of three samples and libraries, one read
/// group the header does not have, reads without one, and names that are
/// written with escapes.
fn grouped_reads(directory: &Path) -> PathBuf {
    let mut text = many_reads::header();
    for (id, sample, library) in [
        ("rg1", "sample A", "lib;1"),
        ("rg2", "sample A", "lib2"),
        ("rg%3", "B", "lib2"),
    ] {
        let _ = writeln!(text, "@RG\tID:{id}\tSM:{sample}\tLB:{library}");
    }
    for (index, line) in many_reads::records(3_000).iter().enumerate() {
        text.push_str(line);
        match index % 5 {
            0 => text.push_str("\tRG:Z:rg1"),
            1 => text.push_str("\tRG:Z:rg2"),
            2 => text.push_str("\tRG:Z:rg%3"),
            3 => text.push_str("\tRG:Z:unknown"),
            _ => {}
        }
        text.push('\n');
    }
    let path = directory.join("grouped.sam");
    fs::write(&path, text).expect("file written");
    path
}

fn path_text(path: &Path) -> String {
    path.to_string_lossy().into_owned()
}

/// The runs whose summary files are checked: every alignment file of the
/// fixtures without a reference and with each FASTA file there, and runs with
/// the options that change what the file says.
fn runs(test: &str) -> Vec<Run> {
    let root = repository();
    let fixtures = root.join("tests/fixtures");
    let mut inputs = Vec::new();
    for directory in ["", "bam", "cram", "regions"] {
        for entry in fs::read_dir(fixtures.join(directory)).expect("fixtures") {
            let path = entry.expect("entry").path();
            let name = path.to_string_lossy();
            if [".sam", ".sam.gz", ".bam", ".cram"]
                .iter()
                .any(|end| name.ends_with(end))
            {
                inputs.push(path);
            }
        }
    }
    inputs.sort();
    let mut references: Vec<PathBuf> = fs::read_dir(&fixtures)
        .expect("fixtures")
        .map(|entry| entry.expect("entry").path())
        .filter(|path| path.extension().is_some_and(|extension| extension == "fa"))
        .collect();
    references.sort();

    let base = work(test);
    let mut planned: Vec<Vec<String>> = Vec::new();
    for input in &inputs {
        planned.push(vec!["-i".to_owned(), path_text(input)]);
        for reference in &references {
            planned.push(vec![
                "-i".to_owned(),
                path_text(input),
                "-r".to_owned(),
                path_text(reference),
            ]);
        }
    }
    let grouped = path_text(&grouped_reads(&base));
    let regions = fixtures.join("regions");
    let reads = path_text(&regions.join("reads.bam"));
    let options: [&[&str]; 11] = [
        &["--by", "reference,sample,library,read-group"],
        &["--by", "read-group", "--window", "1"],
        &["--by", "sample,reference", "--window", "300"],
        &["--by", "library", "--min-reads-per-stratum", "700"],
        &["--by", "reference", "--min-reads-per-stratum", "1000000"],
        &["--subsample", "0.3", "--seed", "7"],
        &["--max-reads", "100"],
        &["--subsample", "1", "--max-reads", "2999", "--threads", "3"],
        &["--references", "chrB"],
        &["--references", "chrB,chrZ", "--by", "reference"],
        &["--min-reads-per-stratum", "0", "--by", "reference"],
    ];
    for more in options {
        let mut args = vec!["-i".to_owned(), grouped.clone()];
        args.extend(more.iter().map(|&arg| arg.to_owned()));
        planned.push(args);
    }
    // Other numbers of reference bases next to the reads, per group too,
    // other kinds of library, and the reads of pairs.
    for (input, reference, more) in [
        (
            "two_refs.sam",
            "two_refs.fa",
            &["--by", "reference", "--around", "3"][..],
        ),
        ("basic.sam", "ref1.fa", &["--around", "0"][..]),
        (
            "softclip.sam",
            "ref1.fa",
            &["--around", "25", "--window", "5"][..],
        ),
        // The kinds of library.
        (
            "library.sam",
            "library.fa",
            &["--library", "ss", "--treatment", "half"][..],
        ),
        (
            "library.sam",
            "library.fa",
            &["--treatment", "full", "--by", "reference", "--around", "0"][..],
        ),
        // Groups whose damage shows another kind of library.
        (
            "kinds/mixed.bam",
            "library.fa",
            &[
                "--by",
                "read-group",
                "--library",
                "ss",
                "--treatment",
                "half",
            ][..],
        ),
        // The reads of pairs, each as a molecule, and as fragments by group.
        ("library_pairs.sam", "library.fa", &["--pairs", "reads"][..]),
        (
            "library_pairs.sam",
            "library.fa",
            &["--by", "reference", "--window", "35"][..],
        ),
    ] {
        let mut args = vec![
            "-i".to_owned(),
            path_text(&fixtures.join(input)),
            "-r".to_owned(),
            path_text(&fixtures.join(reference)),
        ];
        args.extend(more.iter().map(|&arg| arg.to_owned()));
        planned.push(args);
    }
    for bed in [
        "at_the_edge.bed",
        "edges.bed",
        "scattered.bed",
        "sites.bed",
        "wide.bed",
    ] {
        planned.push(vec![
            "-i".to_owned(),
            reads.clone(),
            "--regions".to_owned(),
            path_text(&regions.join(bed)),
            "--by".to_owned(),
            "reference".to_owned(),
        ]);
    }
    // Reference positions taken as N, with the tags and with a reference.
    let mask = path_text(&fixtures.join("mask/library_mask.bed"));
    planned.push(vec![
        "-i".to_owned(),
        path_text(&fixtures.join("library_pairs.sam")),
        "--mask-bed".to_owned(),
        mask.clone(),
    ]);
    planned.push(vec![
        "-i".to_owned(),
        path_text(&fixtures.join("library.sam")),
        "-r".to_owned(),
        path_text(&fixtures.join("library.fa")),
        "--mask-bed".to_owned(),
        mask,
        "--by".to_owned(),
        "reference".to_owned(),
    ]);
    planned.push(vec![
        "-i".to_owned(),
        reads,
        "--references".to_owned(),
        "chrA,chrD".to_owned(),
        "--regions".to_owned(),
        path_text(&regions.join("wide.bed")),
    ]);

    planned
        .into_iter()
        .enumerate()
        .filter_map(|(number, args)| {
            let name = args.join(" ");
            profile(name, &args, base.join(format!("{number:03}")))
        })
        .collect()
}

/// Every schema kept in `schema/`, that of each version written so far, is
/// a schema of draft 2020-12 whose name, identifier and one value of
/// `format_version` are those of its version.
#[test]
fn the_schema_is_a_schema_of_draft_2020_12() {
    let mut versions = Vec::new();
    for entry in fs::read_dir(repository().join("schema")).expect("the schema folder") {
        let path = entry.expect("an entry").path();
        let name = path
            .file_name()
            .and_then(|name| name.to_str())
            .expect("a name in UTF-8")
            .to_owned();
        // That of `fit.json` is checked in `documented.rs`.
        if name.starts_with("fit-") {
            continue;
        }
        let version = name
            .strip_prefix("damageprofiler-rs-")
            .and_then(|rest| rest.strip_suffix(".schema.json"))
            .unwrap_or_else(|| panic!("{name} is not the schema of a version"));
        let text = fs::read_to_string(&path).expect("the schema is read");
        let schema: Value = serde_json::from_str(&text).expect("the schema is JSON");
        assert_eq!(
            schema["$schema"], "https://json-schema.org/draft/2020-12/schema",
            "{name}"
        );
        if let Err(error) = jsonschema::meta::validate(&schema) {
            panic!("{name}: {error}");
        }
        assert_eq!(
            schema["$id"],
            format!(
                "https://raw.githubusercontent.com/apeltzer/damageprofiler-rs/main/schema/{name}"
            )
        );
        assert_eq!(
            schema["properties"]["format_version"]["const"],
            json!(version),
            "{name}"
        );
        versions.push(version.to_owned());
    }
    versions.sort();
    assert_eq!(
        versions,
        [
            "1.0", "1.1", "1.2", "1.3", "1.4", "1.5", "1.6", "1.7", "1.8"
        ]
    );
}

/// The schema of a version has that version in its name, its identifier and
/// its one value of `format_version`.
#[test]
fn the_schema_is_that_of_the_version_written() {
    let schema = schema();
    let name = format!("damageprofiler-rs-{FORMAT_VERSION}.schema.json");
    assert_eq!(
        schema["$id"],
        format!("https://raw.githubusercontent.com/apeltzer/damageprofiler-rs/main/schema/{name}")
    );
    assert_eq!(
        schema["properties"]["format_version"]["const"],
        json!(FORMAT_VERSION)
    );
    assert!(
        schema_path().ends_with(&name),
        "{}",
        schema_path().display()
    );
}

#[test]
fn every_summary_file_fits_the_schema() {
    let validator = validator();
    let runs = runs("every");
    // Most fixtures are counted without a reference or with one of the five;
    // the others end with an input error and write no summary file.
    assert!(runs.len() >= 120, "only {} runs finished", runs.len());
    let mut all_keys = 0;
    let mut escaped = 0;
    let mut empty = 0;
    let mut failures = Vec::new();
    for run in &runs {
        let document = run.json();
        let found = errors(&validator, &document);
        if !found.is_empty() {
            failures.push(format!("{}:\n  {}", run.name, found.join("\n  ")));
        }
        let strata = document["strata"].as_array().expect("strata");
        for group in &strata[1..] {
            if group["keys"]
                .as_object()
                .is_some_and(|keys| keys.len() == 4)
            {
                all_keys += 1;
            }
            if group["name"]
                .as_str()
                .is_some_and(|name| name.contains('%'))
            {
                escaped += 1;
            }
        }
        if strata[0]["length"].is_null() {
            empty += 1;
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
    // The runs reach the parts of the schema that the fixtures alone do not.
    assert!(all_keys > 0, "no group by all four keys");
    assert!(escaped > 0, "no group with an escaped name");
    assert!(empty > 0, "no run without reads");
}

/// A curve of `frequencies.tsv` as numbers, `None` for `NA`.
fn column(table: &str, stratum: &str, end: &str, name: &str) -> Vec<Option<f64>> {
    let mut lines = table.lines();
    let header: Vec<&str> = lines.next().expect("header").split('\t').collect();
    let at = header
        .iter()
        .position(|&column| column == name)
        .expect(name);
    lines
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .filter(|fields| fields[0] == stratum && fields[1] == end)
        .map(|fields| (fields[at] != "NA").then(|| fields[at].parse().expect("a number")))
        .collect()
}

/// Mean, median, standard deviation with n − 1 in the denominator, smallest
/// and largest value of `[value, count]` pairs; `None` without values.
fn statistics(pairs: &Value) -> Option<[f64; 5]> {
    let mut values = Vec::new();
    for pair in pairs.as_array().expect("pairs") {
        let value = pair[0].as_f64().expect("a value");
        let count = usize::try_from(number(&pair[1])).expect("a count");
        values.extend(std::iter::repeat_n(value, count));
    }
    values.sort_by(f64::total_cmp);
    let (first, last) = (*values.first()?, *values.last()?);
    let n = values.len();
    let mean = values.iter().sum::<f64>() / n as f64;
    let variance = if n == 1 {
        0.0
    } else {
        values
            .iter()
            .map(|value| (value - mean) * (value - mean))
            .sum::<f64>()
            / (n - 1) as f64
    };
    let median = f64::midpoint(values[(n - 1) / 2], values[n / 2]);
    Some([mean, median, variance.sqrt(), first, last])
}

fn number(value: &Value) -> u64 {
    value.as_u64().expect("a count")
}

/// The sites of `strata[].pattern` are sums of the entries of
/// `strata[].counts`, on both strands: 5' `C>T` outside CpG context at the
/// first, the second and the 21st to 25th base, in CpG context at the first;
/// 3' `C>T` and `G>A` at the last base in any context; and at a CpG that
/// ends the molecule, `C>T` at its C and `G>A` at its G.
#[test]
fn the_sites_of_the_pattern_are_sums_of_the_counts() {
    let mut checked = 0;
    for run in runs("pattern") {
        let summary = run.json();
        let window = summary["settings"]["window"].as_u64().expect("a window");
        for stratum in summary["strata"].as_array().expect("strata") {
            let counts = stratum["counts"].as_array().expect("counts");
            let sum = |end: &str,
                       positions: &[usize],
                       reference: &str,
                       changed: &str,
                       context: Option<&str>| {
                let (mut sites, mut to) = (0, 0);
                for entry in counts {
                    let read = entry["read"].as_str().expect("a symbol");
                    if entry["end"] != end
                        || entry["reference"] != reference
                        || !["A", "C", "G", "T"].contains(&read)
                        || context.is_some_and(|context| entry["context"] != context)
                    {
                        continue;
                    }
                    for &position in positions {
                        let count = entry["counts"]
                            .get(position)
                            .map_or(0, |count| count.as_u64().expect("a count"));
                        sites += count;
                        if read == changed {
                            to += count;
                        }
                    }
                }
                (sites, to)
            };
            let background: &[usize] = if window >= 25 {
                &[20, 21, 22, 23, 24]
            } else {
                &[]
            };
            let cpg = Some("CpG");
            let non_cpg = Some("nonCpG");
            for (key, (sites, changed)) in [
                ("5p_first_c_to_t", sum("5p", &[0], "C", "T", non_cpg)),
                ("5p_second_c_to_t", sum("5p", &[1], "C", "T", non_cpg)),
                (
                    "5p_background_c_to_t",
                    sum("5p", background, "C", "T", non_cpg),
                ),
                ("5p_first_cpg_c_to_t", sum("5p", &[0], "C", "T", cpg)),
                ("3p_last_c_to_t", sum("3p", &[0], "C", "T", None)),
                ("3p_last_g_to_a", sum("3p", &[0], "G", "A", None)),
                ("3p_cpg_c_to_t", sum("3p", &[1], "C", "T", cpg)),
                ("3p_cpg_g_to_a", sum("3p", &[0], "G", "A", cpg)),
            ] {
                let entry = &stratum["pattern"]["sites"][key];
                let at = format!("{}: {}: {key}", run.name, stratum["name"]);
                assert_eq!(entry["sites"], sites, "{at}");
                assert_eq!(entry["changed"], changed, "{at}");
                if sites == 0 {
                    assert_eq!(entry["rate"], Value::Null, "{at}");
                } else {
                    assert_eq!(entry["rate"], changed as f64 / sites as f64, "{at}");
                }
            }
            checked += 1;
        }
    }
    assert!(checked > 100, "{checked} strata");
}

/// The tables written again from the summary file are the tables, byte for
/// byte: the numbers of every stratum and the order of the rows.
#[test]
fn the_summary_file_holds_the_numbers_of_the_tables() {
    let runs = runs("tables");
    let mut checked = 0;
    for run in &runs {
        let document = run.json();
        let window = document["settings"]["window"].as_u64().expect("window");
        let around = document["settings"]["around"].as_u64().expect("around");
        let mut counts =
            String::from("stratum\tend\tstrand\tposition\treference\tread\tcontext\tcount\n");
        let mut lengths = String::from("stratum\tstrand\tlength\tcount\n");
        let mut distances = String::from("stratum\tedit_distance\tcount\n");
        let mut identities = String::from("stratum\tidentity\tcount\n");
        let mut composition = String::from("stratum\tend\tstrand\tposition\tA\tC\tG\tT\tN\n");
        let frequencies = run.text("frequencies.tsv");
        for stratum in document["strata"].as_array().expect("strata") {
            let name = stratum["name"].as_str().expect("name");
            // counts.tsv has a row for each position of an entry where the
            // count is not 0, by position first.
            let entries = stratum["counts"].as_array().expect("counts");
            let mut rows = Vec::new();
            for (order, entry) in entries.iter().enumerate() {
                let along = entry["counts"].as_array().expect("counts along");
                assert_eq!(along.len() as u64, window, "{}", run.name);
                assert!(along.iter().any(|count| number(count) > 0), "{}", run.name);
                for (position, count) in along.iter().enumerate() {
                    if number(count) > 0 {
                        rows.push((position, order, entry, number(count)));
                    }
                }
            }
            rows.sort_by_key(|&(position, order, _, _)| (position, order));
            // Entries are in the order of end and strand, so sorting by
            // position puts each end and strand apart again only if done
            // within them.
            for end in ["5p", "3p"] {
                for strand in ["+", "-"] {
                    for (position, _, entry, count) in &rows {
                        if entry["end"] == end && entry["strand"] == strand {
                            let _ = writeln!(
                                counts,
                                "{name}\t{end}\t{strand}\t{}\t{}\t{}\t{}\t{count}",
                                position + 1,
                                entry["reference"].as_str().expect("reference"),
                                entry["read"].as_str().expect("read"),
                                entry["context"].as_str().expect("context"),
                            );
                        }
                    }
                }
            }
            for strand in ["+", "-"] {
                for pair in stratum["lengths"][strand].as_array().expect("lengths") {
                    let _ = writeln!(lengths, "{name}\t{strand}\t{}\t{}", pair[0], pair[1]);
                }
            }
            for pair in stratum["edit_distance"].as_array().expect("edit distance") {
                let _ = writeln!(distances, "{name}\t{}\t{}", pair[0], pair[1]);
            }
            for pair in stratum["identity"].as_array().expect("identity") {
                let percent = pair[0].as_f64().expect("a percent");
                let _ = writeln!(identities, "{name}\t{percent:.1}\t{}", pair[1]);
            }
            // Their statistics, from the same pairs.
            for (key, pairs) in [
                ("edit_distance_stats", "edit_distance"),
                ("identity_stats", "identity"),
            ] {
                let what = format!("{}: {name} {key}", run.name);
                match statistics(&stratum[pairs]) {
                    None => assert!(stratum[key].is_null(), "{what}"),
                    Some(expected) => {
                        for (field, expected) in ["mean", "median", "std_dev", "min", "max"]
                            .iter()
                            .zip(expected)
                        {
                            let value = stratum[key][field].as_f64().expect("a number");
                            assert!(
                                (value - expected).abs() <= 1e-9 * expected.abs().max(1.0),
                                "{what} {field}: {value} is not {expected}"
                            );
                        }
                    }
                }
            }
            for end in ["5p", "3p"] {
                for strand in ["+", "-"] {
                    // The reference bases next to the end first, the
                    // farthest first; index 0 of the lists is next to it.
                    let flanks = &stratum["flanks"][end][strand];
                    for distance in (0..around as usize).rev() {
                        let _ = write!(composition, "{name}\t{end}\t{strand}\t-{}", distance + 1);
                        for base in ["A", "C", "G", "T", "N"] {
                            let along = flanks[base].as_array().expect("flanks along");
                            assert_eq!(along.len() as u64, around, "{}", run.name);
                            let _ = write!(composition, "\t{}", number(&along[distance]));
                        }
                        composition.push('\n');
                    }
                    let bases = &stratum["composition"][end][strand];
                    for position in 0..window as usize {
                        let _ = write!(composition, "{name}\t{end}\t{strand}\t{}", position + 1);
                        for base in ["A", "C", "G", "T", "N"] {
                            let along = bases[base].as_array().expect("bases along");
                            assert_eq!(along.len() as u64, window, "{}", run.name);
                            let _ = write!(composition, "\t{}", number(&along[position]));
                        }
                        composition.push('\n');
                    }
                }
                for (curve, column_name) in [("C>T", "C>T"), ("G>A", "G>A")] {
                    let from_json: Vec<Option<f64>> = stratum["damage"][end][curve]
                        .as_array()
                        .expect("curve")
                        .iter()
                        .map(Value::as_f64)
                        .collect();
                    assert_eq!(
                        from_json,
                        column(&frequencies, name, end, column_name),
                        "{}: {name} {end} {curve}",
                        run.name
                    );
                }
            }
            // The reads of a stratum are those on its two strands, and the
            // molecules of its length histograms are as many, unless reads of
            // pairs were counted as the ends of their fragments: a last read
            // gives no length, and a first read only that of a proper pair.
            let mates = number(&document["reads"]["first_mates"])
                + number(&document["reads"]["last_mates"]);
            let mut reads = 0;
            for (strand, key) in [("+", "reads_forward"), ("-", "reads_reverse")] {
                let molecules: u64 = stratum["lengths"][strand]
                    .as_array()
                    .expect("lengths")
                    .iter()
                    .map(|pair| number(&pair[1]))
                    .sum();
                let on_strand = number(&stratum[key]);
                if mates == 0 {
                    assert_eq!(molecules, on_strand, "{}: {name} {strand}", run.name);
                } else {
                    assert!(molecules <= on_strand, "{}: {name} {strand}", run.name);
                }
                reads += on_strand;
            }
            assert_eq!(reads, number(&stratum["reads"]), "{}: {name}", run.name);
        }
        assert_eq!(counts, run.text("counts.tsv"), "{}", run.name);
        assert_eq!(lengths, run.text("lengths.tsv"), "{}", run.name);
        assert_eq!(distances, run.text("edit_distance.tsv"), "{}", run.name);
        assert_eq!(identities, run.text("identity.tsv"), "{}", run.name);
        assert_eq!(composition, run.text("composition.tsv"), "{}", run.name);
        checked += 1;
    }
    assert!(checked >= 120, "only {checked} runs");
}

/// The schema says no to what it does not describe, so that a file that fits
/// it holds nothing else.
#[test]
fn the_schema_refuses_what_it_does_not_describe() {
    let validator = validator();
    let directory = work("refuses");
    let grouped = grouped_reads(&directory);
    let run = profile(
        "grouped".to_owned(),
        &[
            "-i".to_owned(),
            path_text(&grouped),
            "--by".to_owned(),
            "read-group".to_owned(),
            "--window".to_owned(),
            "3".to_owned(),
        ],
        directory.join("out"),
    )
    .expect("the run finishes");
    let valid = run.json();
    assert_eq!(errors(&validator, &valid), Vec::<String>::new());

    type Change = fn(&mut Value);
    let changes: [(&str, Change); 25] = [
        ("a key at the top", |document| {
            document["extra"] = json!(1);
        }),
        ("another format version", |document| {
            document["format_version"] = json!("1.0");
        }),
        ("unmapped reads counted", |document| {
            document["settings"]["excluded_flags"] = json!(["secondary"]);
        }),
        ("unmapped reads required", |document| {
            document["settings"]["required_flags"] = json!(["unmapped"]);
        }),
        ("a flag that is not one", |document| {
            document["settings"]["required_flags"] = json!(["merged"]);
        }),
        ("a base quality above that of SAM", |document| {
            document["settings"]["min_base_quality"] = json!(94);
        }),
        ("no shortest length", |document| {
            document["settings"]["min_length"] = json!(0);
        }),
        ("a reason to leave a read out that is not one", |document| {
            document["reads"]["filtered"]["other"] = json!(0);
        }),
        ("a key in the settings", |document| {
            document["settings"]["extra"] = json!(null);
        }),
        ("a reason to skip a read that is not one", |document| {
            document["reads"]["skipped"]["other"] = json!(0);
        }),
        ("a key in a stratum", |document| {
            document["strata"][1]["extra"] = json!([]);
        }),
        ("keys for all reads", |document| {
            document["strata"][0]["keys"] = json!({ "read_group": "all" });
        }),
        ("a group without keys", |document| {
            document["strata"][1]
                .as_object_mut()
                .expect("a group")
                .remove("keys");
        }),
        ("a key of --by that is not one", |document| {
            document["strata"][1]["keys"] = json!({ "lane": "1" });
        }),
        ("all reads not first", |document| {
            document["strata"][0]["name"] = json!("first");
        }),
        ("a context for a reference A", |document| {
            let entry = json!({
                "end": "5p", "strand": "+", "reference": "A", "read": "A",
                "context": "CpG", "counts": [1, 0, 0]
            });
            document["strata"][0]["counts"]
                .as_array_mut()
                .expect("counts")
                .push(entry);
        }),
        ("no context for a reference C", |document| {
            let entry = json!({
                "end": "5p", "strand": "+", "reference": "C", "read": "T",
                "context": ".", "counts": [1, 0, 0]
            });
            document["strata"][0]["counts"]
                .as_array_mut()
                .expect("counts")
                .push(entry);
        }),
        ("a length that no read has", |document| {
            document["strata"][0]["lengths"]["+"]
                .as_array_mut()
                .expect("lengths")
                .push(json!([1000, 0]));
        }),
        ("a frequency above 1", |document| {
            document["strata"][0]["damage"]["5p"]["C>T"][0] = json!(1.5);
        }),
        ("a base of the composition that is not one", |document| {
            document["strata"][0]["composition"]["3p"]["-"]["U"] = json!([0, 0, 0]);
        }),
        ("no number of bases next to the reads", |document| {
            document["settings"]
                .as_object_mut()
                .expect("settings")
                .remove("around");
        }),
        (
            "a stratum without the bases next to its reads",
            |document| {
                document["strata"][1]
                    .as_object_mut()
                    .expect("a group")
                    .remove("flanks");
            },
        ),
        ("a base next to the reads that is not one", |document| {
            document["strata"][0]["flanks"]["5p"]["+"]["U"] = json!([]);
        }),
        (
            "a composition of the reference without its sequences",
            |document| {
                document["reference_composition"] =
                    json!({ "A": 1, "C": 1, "G": 1, "T": 1, "N": 0 });
            },
        ),
        ("a negative count of reference bases", |document| {
            document["reference_composition"] =
                json!({ "sequences": 1, "A": -1, "C": 1, "G": 1, "T": 1, "N": 0 });
        }),
    ];
    for (what, change) in changes {
        let mut document = valid.clone();
        change(&mut document);
        assert!(
            !validator.is_valid(&document),
            "the schema lets through {what}"
        );
    }
}
