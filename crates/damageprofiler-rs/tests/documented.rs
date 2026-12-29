//! What the commands write is what the documentation says: every file is in
//! `docs/files.md`, every column in the section of its table, and `fit.json`
//! fits its schema.

use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};

use assert_cmd::Command;
use serde_json::{Value, json};

fn repository() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

fn page(name: &str) -> String {
    fs::read_to_string(repository().join("docs").join(name)).expect("a page")
}

fn work(test: &str) -> PathBuf {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("documented")
        .join(test);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old output removed");
    }
    fs::create_dir_all(&directory).expect("directory made");
    directory
}

/// Runs a command; `{}` in an argument is the folder of the fixtures.
fn run(directory: &Path, args: &[&str]) {
    let fixtures = repository().join("tests/fixtures");
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .current_dir(directory)
        .args(
            args.iter()
                .map(|arg| arg.replace("{}", &fixtures.to_string_lossy())),
        )
        .output()
        .expect("the command runs");
    assert!(output.status.success(), "{args:?}: {output:?}");
}

/// The files below a folder, with `/` between the parts of their paths.
fn files(directory: &Path) -> BTreeSet<String> {
    let mut found = BTreeSet::new();
    let mut folders = vec![directory.to_owned()];
    while let Some(folder) = folders.pop() {
        for entry in fs::read_dir(folder).expect("a folder") {
            let path = entry.expect("an entry").path();
            if path.is_dir() {
                folders.push(path);
            } else {
                let path = path.strip_prefix(directory).expect("below it");
                found.insert(path.to_string_lossy().replace('\\', "/"));
            }
        }
    }
    found
}

/// The part of a page below a heading, up to the next of the same rank or a
/// higher one.
fn section<'a>(page: &'a str, heading: &str) -> &'a str {
    let start = page
        .find(&format!("\n{heading}\n"))
        .unwrap_or_else(|| panic!("no heading {heading}"))
        + heading.len()
        + 2;
    let rank = heading.chars().take_while(|&c| c == '#').count();
    let end = (1..=rank)
        .filter_map(|rank| page[start..].find(&format!("\n{} ", "#".repeat(rank))))
        .min()
        .unwrap_or(page.len() - start);
    &page[start..start + end]
}

/// The files in the first column of the tables of a section.
fn listed(section: &str) -> BTreeSet<String> {
    section
        .lines()
        .filter_map(|line| line.strip_prefix("| "))
        .filter_map(|line| line.split(" | ").next())
        .flat_map(|cell| cell.split('`').skip(1).step_by(2))
        .map(str::to_owned)
        .collect()
}

#[test]
fn every_file_is_on_the_page_of_all_files() {
    let directory = work("files");
    let all = page("files.md");
    run(
        &directory,
        &[
            "profile",
            "-i",
            "{}/simulated.sam",
            "-r",
            "{}/simulated.fa",
            "-o",
            "profile",
            "--emit",
            "mapdamage-2.2.3,pmdtools-0.60",
        ],
    );
    run(
        &directory,
        &[
            "fit",
            "-i",
            "profile/damageprofiler-rs.json",
            "-o",
            "fit",
            "--mcmc",
            "--iter",
            "1000",
            "--burn",
            "500",
            "--emit",
            "mapdamage-2.2.3",
        ],
    );
    run(
        &directory,
        &[
            "report",
            "-i",
            "profile/damageprofiler-rs.json",
            "-o",
            "report",
        ],
    );
    run(
        &directory,
        &[
            "legacy",
            "-i",
            "{}/two_refs.sam",
            "-r",
            "{}/two_refs.fa",
            "-o",
            "legacy",
            "-sf",
            "{}/species.txt",
        ],
    );
    let named = |folder: &str| -> BTreeSet<String> {
        files(&directory.join(folder))
            .iter()
            .map(|file| {
                file.replace("results_simulated", "results_<input>")
                    .replace("two_refs.sam_summary", "<input>_summary")
            })
            .collect()
    };
    assert_eq!(named("profile"), listed(section(&all, "## `profile`")));
    assert_eq!(named("fit"), listed(section(&all, "## `fit`")));
    let again: BTreeSet<String> = listed(section(&all, "## `profile`"))
        .into_iter()
        .filter(|file| file.starts_with("plots/") || file == "report.html")
        .collect();
    assert_eq!(named("report"), again);
    // Of a folder for each name, the files in it.
    let legacy: BTreeSet<String> = named("legacy")
        .iter()
        .map(|file| file.rsplit('/').next().unwrap_or_default().to_owned())
        .collect();
    assert_eq!(legacy, listed(section(&all, "## `legacy`")));
}

#[test]
fn every_column_is_in_the_section_of_its_table() {
    let directory = work("columns");
    run(
        &directory,
        &[
            "profile",
            "-i",
            "{}/simulated.sam",
            "-r",
            "{}/simulated.fa",
            "-o",
            "out",
            "--by",
            "reference,sample,library,read-group",
            "--no-plots",
            "--no-report",
            "--score-table",
            "out/scores.tsv",
        ],
    );
    run(
        &directory,
        &[
            "fit",
            "-i",
            "out/damageprofiler-rs.json",
            "-o",
            "out",
            "--mcmc",
            "--iter",
            "1000",
            "--burn",
            "500",
        ],
    );
    let (profile, fit, score) = (
        page("profile-output.md"),
        page("fit-output.md"),
        page("score-output.md"),
    );
    let mut tables = 0;
    for file in files(&directory.join("out")) {
        if !file.ends_with(".tsv") {
            continue;
        }
        let text = match file.as_str() {
            "scores.tsv" => section(&score, "## The table"),
            "fit.tsv" | "decay.tsv" => section(&fit, &format!("## `{file}`")),
            "posterior.tsv" | "correction.tsv" => section(&fit, &format!("### `{file}`")),
            _ => section(&profile, &format!("### `{file}`")),
        };
        let table = fs::read_to_string(directory.join("out").join(&file)).expect("a table");
        for column in table.lines().next().expect("a header").split('\t') {
            // Said once for all tables of `profile`.
            let common = column == "stratum" && profile.contains(&format!("### `{file}`"));
            assert!(
                common || text.contains(&format!("`{column}`")),
                "{file}: the column {column} is not described"
            );
        }
        tables += 1;
    }
    assert_eq!(tables, 12);
}

fn fit_schema() -> Value {
    let path = repository().join("schema/fit-1.0.schema.json");
    serde_json::from_str(&fs::read_to_string(path).expect("the schema is read")).expect("JSON")
}

/// Runs `fit` on an input with every option that changes the layout of
/// `fit.json`, checks each file, and says what kinds of groups there were.
fn check_fits(input: &str, reference: Option<&str>) -> BTreeSet<&'static str> {
    let directory = work(&format!("fit-schema/{input}-{}", reference.is_some()));
    let validator = jsonschema::draft202012::new(&fit_schema()).expect("the schema compiles");
    let short = ["--mcmc", "--iter", "100", "--burn", "20", "--adjust", "2"];
    let mut kinds = BTreeSet::new();
    let sam = format!("{{}}/{input}.sam");
    let fasta = reference.map(|name| format!("{{}}/{name}.fa"));
    let mut args = vec!["profile", "-i", &sam, "-o", "run", "--by", "reference"];
    args.extend(["--no-plots", "--no-report"]);
    if let Some(fasta) = &fasta {
        args.extend(["-r", fasta]);
    }
    run(&directory, &args);
    for options in [
        &[][..],
        &["--jukes-cantor", "--ends", "5p"],
        &["--different-overhangs", "--nicks", "raw"],
        &["--ends", "3p", "--nicks", "fixed"],
        &["--var-disp"],
    ] {
        for chain in [&[][..], &short[..]] {
            if options == ["--var-disp"] && chain.is_empty() {
                continue;
            }
            let mut args = vec!["fit", "-i", "run/damageprofiler-rs.json", "-o", "fit"];
            args.extend(options);
            args.extend(chain);
            run(&directory, &args);
            let text = fs::read_to_string(directory.join("fit/fit.json")).expect("fit.json");
            let document: Value = serde_json::from_str(&text).expect("JSON");
            let errors: Vec<String> = validator
                .iter_errors(&document)
                .map(|error| format!("{}: {error}", error.instance_path()))
                .collect();
            assert!(errors.is_empty(), "{input} {args:?}: {errors:#?}");
            for group in document["strata"].as_array().expect("strata") {
                kinds.insert(match group.get("posterior") {
                    None => "without a chain",
                    Some(Value::Null) => "nothing to fit",
                    Some(_) => "a posterior",
                });
            }
        }
    }
    kinds
}

/// On data that can be fitted, on too little, and on none.
#[test]
fn every_fit_json_fits_its_schema() {
    let kinds: BTreeSet<&str> = std::thread::scope(|scope| {
        let inputs = [
            ("simulated", Some("simulated")),
            ("simulated", None),
            ("two_refs", Some("two_refs")),
            ("basic", None),
            ("header_only", None),
        ]
        .map(|(input, reference)| scope.spawn(move || check_fits(input, reference)));
        inputs
            .into_iter()
            .flat_map(|input| input.join().expect("an input that fits the schema"))
            .collect()
    });
    assert_eq!(kinds.len(), 3, "{kinds:?}");
}

#[test]
fn the_schema_of_fit_refuses_what_it_does_not_describe() {
    let schema = fit_schema();
    jsonschema::meta::validate(&schema).expect("a schema of its draft");
    let validator = jsonschema::draft202012::new(&schema).expect("the schema compiles");
    let directory = work("fit-refuses");
    run(
        &directory,
        &[
            "profile",
            "-i",
            "{}/simulated.sam",
            "-o",
            "run",
            "--no-plots",
            "--no-report",
        ],
    );
    run(
        &directory,
        &[
            "fit",
            "-i",
            "run/damageprofiler-rs.json",
            "-o",
            "fit",
            "--mcmc",
            "--iter",
            "1000",
            "--burn",
            "200",
        ],
    );
    let text = fs::read_to_string(directory.join("fit/fit.json")).expect("fit.json");
    let good: Value = serde_json::from_str(&text).expect("JSON");
    assert!(validator.is_valid(&good));
    for (place, key, value) in [
        ("", "more", json!(1)),
        ("", "format_version", json!("0.1")),
        ("/settings", "more", json!(1)),
        ("/settings/mcmc", "more", json!(1)),
        ("/strata/0", "more", json!(1)),
        ("/strata/0", "log_likelihood", json!("NA")),
        ("/strata/0/parameters", "sigma", json!(1)),
        ("/strata/0/parameters/theta", "estimate", json!(-1)),
        ("/strata/0/decay", "p_value", json!(2)),
        ("/strata/0/posterior", "sigma", json!(1)),
        ("/strata/0/posterior/theta", "more", json!(1)),
        ("/strata/0/correction", "7p", json!(1)),
        ("/strata/0/correction/5p", "C>T", json!([2])),
    ] {
        let mut bad = good.clone();
        bad.pointer_mut(place)
            .and_then(Value::as_object_mut)
            .expect("an object")
            .insert(key.to_owned(), value);
        assert!(!validator.is_valid(&bad), "{place}/{key} is let through");
    }
}
