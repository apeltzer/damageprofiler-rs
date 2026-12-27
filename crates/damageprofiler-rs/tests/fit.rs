//! `fit`: the parameters of the damage model from the summary file of
//! `profile`.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Output;

use assert_cmd::Command;
use serde_json::Value;

fn fixture(name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures")
        .join(name)
        .to_string_lossy()
        .into_owned()
}

/// An empty directory for a test.
fn work(test: &str) -> PathBuf {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("fit")
        .join(test);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old output removed");
    }
    fs::create_dir_all(&directory).expect("directory made");
    directory
}

fn run(directory: &Path, args: &[&str]) -> Output {
    Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .current_dir(directory)
        .args(args)
        .output()
        .expect("the command runs")
}

/// Runs `profile` into `run` in the directory.
fn profile(directory: &Path, args: &[&str]) {
    let mut all = vec!["profile", "-o", "run", "--no-plots", "--no-report"];
    all.extend(args);
    let output = run(directory, &all);
    assert!(output.status.success(), "{output:?}");
}

/// Runs `fit` on the run of [`profile`] and gives its messages.
fn fit(directory: &Path, args: &[&str]) -> String {
    let mut all = vec!["fit", "-i", "run/damageprofiler-rs.json", "-o", "fit"];
    all.extend(args);
    let output = run(directory, &all);
    assert!(output.status.success(), "{output:?}");
    String::from_utf8_lossy(&output.stderr).into_owned()
}

/// The rows of `fit.tsv`: group, parameter, and estimate with its interval.
fn rows(directory: &Path) -> Vec<(String, String, [f64; 3])> {
    let text = fs::read_to_string(directory.join("fit/fit.tsv")).expect("fit.tsv");
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some("stratum\treads\tparameter\testimate\tlower\tupper")
    );
    lines
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            // NaN for the NA of a parameter that the data say nothing of.
            let number = |at: usize| match fields[at] {
                "NA" => f64::NAN,
                field => field.parse().expect("a number"),
            };
            (
                fields[0].to_owned(),
                fields[2].to_owned(),
                [number(3), number(4), number(5)],
            )
        })
        .collect()
}

fn json(directory: &Path) -> Value {
    let text = fs::read_to_string(directory.join("fit/fit.json")).expect("fit.json");
    serde_json::from_str(&text).expect("JSON")
}

/// What `nlminb` of R 4.6.2 finds for the counts of mapDamage on the same
/// reads, with the likelihood in mapDamage's own R functions and the matrix
/// of substitutions the right way round
/// (`docs/decisions/0027-maximum-likelihood.md`).
#[test]
fn the_estimates_are_those_that_r_finds() {
    let directory = work("against-r");
    let (reads, reference) = (fixture("simulated.sam"), fixture("simulated.fa"));
    profile(&directory, &["-i", &reads, "-r", &reference]);
    for (options, expected, likelihood) in [
        (
            &[][..],
            &[
                ("theta", 0.0048278),
                ("rho", 1.15106),
                ("delta_d", 0.0302938),
                ("delta_s", 1.0),
                ("lambda", 0.264986),
            ][..],
            -376.411095,
        ),
        (
            &["--jukes-cantor"],
            &[
                ("theta", 0.00540031),
                ("delta_d", 0.0300178),
                ("delta_s", 1.0),
                ("lambda", 0.264911),
            ],
            -376.777428,
        ),
    ] {
        fit(&directory, options);
        let rows = rows(&directory);
        assert_eq!(rows.len(), expected.len());
        for ((group, name, [estimate, lower, upper]), (theirs, value)) in rows.iter().zip(expected)
        {
            assert_eq!((group.as_str(), name.as_str()), ("all", *theirs));
            assert!((estimate - value).abs() < 1e-5 * value, "{name} {estimate}");
            assert!(lower <= estimate && estimate <= upper && lower < upper);
        }
        let ours = json(&directory)["strata"][0]["log_likelihood"]
            .as_f64()
            .expect("a number");
        assert!((ours - likelihood).abs() < 1e-5, "{ours}");
    }
}

#[test]
fn both_files_have_the_same_numbers() {
    let directory = work("both-files");
    let (reads, reference) = (fixture("library.sam"), fixture("library.fa"));
    profile(&directory, &["-i", &reads, "-r", &reference]);
    fit(&directory, &["--different-overhangs"]);
    let document = json(&directory);
    let parameters = &document["strata"][0]["parameters"];
    let rows = rows(&directory);
    assert_eq!(rows.len(), 6);
    assert_eq!(rows[5].1, "lambda_right");
    for (_, name, numbers) in rows {
        for (key, number) in ["estimate", "lower", "upper"].iter().zip(numbers) {
            let ours = &parameters[&name][key];
            if !number.is_finite() {
                assert!(ours.is_null());
            } else {
                assert_eq!(ours.as_f64(), Some(number), "{name} {key}");
            }
        }
    }
    // The data say nothing of rho: these reads have no other mismatch.
    assert!(parameters["rho"]["upper"].is_null());
    assert_eq!(document["settings"]["composition"]["from"], "reference");
}

/// Each group has the fit of a run on its reads alone.
#[test]
fn a_group_is_fitted_as_its_reads_alone() {
    let directory = work("groups");
    let reads = fixture("kinds/mixed.bam");
    profile(&directory, &["-i", &reads, "--by", "read-group"]);
    fit(&directory, &["--jukes-cantor", "--nicks", "fixed"]);
    let groups = rows(&directory);
    let document = json(&directory);
    let names: Vec<&str> = document["strata"]
        .as_array()
        .expect("a list")
        .iter()
        .map(|entry| entry["name"].as_str().expect("a name"))
        .collect();
    assert!(names.len() > 2, "{names:?}");

    let summary: Value = serde_json::from_str(
        &fs::read_to_string(directory.join("run/damageprofiler-rs.json")).expect("the summary"),
    )
    .expect("JSON");
    for (index, name) in names.iter().enumerate().skip(1) {
        // The summary file with this group as all of its reads.
        let mut alone = summary.clone();
        let mut entry = summary["strata"][index].clone();
        entry.as_object_mut().expect("an object").remove("keys");
        entry["name"] = "all".into();
        alone["reads"]["used"] = entry["reads"].clone();
        alone["settings"]["by"] = Value::Array(Vec::new());
        alone["strata_counted"] = 0.into();
        alone["strata"] = Value::Array(vec![entry]);
        fs::write(
            directory.join("run/damageprofiler-rs.json"),
            alone.to_string(),
        )
        .expect("written");
        fit(&directory, &["--jukes-cantor", "--nicks", "fixed"]);
        let of_group: Vec<_> = groups
            .iter()
            .filter(|(group, _, _)| group == name)
            .map(|(_, parameter, numbers)| (parameter.clone(), *numbers))
            .collect();
        let of_reads: Vec<_> = rows(&directory)
            .into_iter()
            .map(|(_, parameter, numbers)| (parameter, numbers))
            .collect();
        assert_eq!(of_group.len(), 4, "{name}");
        assert_eq!(of_group, of_reads, "{name}");
    }
}

#[test]
fn a_single_stranded_library_has_no_nicks() {
    let directory = work("single-stranded");
    let reads = fixture("kinds/ss_none.bam");
    profile(&directory, &["-i", &reads, "--library", "ss"]);
    let messages = fit(&directory, &[]);
    assert!(
        messages.contains("the run had no reference file"),
        "{messages}"
    );
    let document = json(&directory);
    assert_eq!(document["strata"][0]["nicks"], "single-stranded");
    assert_eq!(document["settings"]["composition"]["from"], "reads");
    let delta_s = rows(&directory)[3].2;
    assert!(delta_s[1] > 0.1, "{delta_s:?}");

    let output = run(
        &directory,
        &[
            "fit",
            "-i",
            "run/damageprofiler-rs.json",
            "-o",
            "x",
            "--nicks",
            "raw",
        ],
    );
    assert_eq!(output.status.code(), Some(1));
    assert!(!directory.join("x").exists());
}

#[test]
fn a_run_without_reads_gives_files_without_estimates() {
    let directory = work("no-reads");
    profile(&directory, &["-i", &fixture("header_only.sam")]);
    for options in [&[][..], &["--jukes-cantor"]] {
        let messages = fit(&directory, options);
        assert!(messages.contains("nothing to fit"), "{messages}");
        assert!(rows(&directory).is_empty());
        assert!(json(&directory)["strata"][0]["log_likelihood"].is_null());
    }
}

#[test]
fn what_cannot_be_fitted_is_refused() {
    let directory = work("refused");
    profile(
        &directory,
        &["-i", &fixture("library.sam"), "--window", "60"],
    );
    for (options, code, message) in [
        (&["--positions", "61"][..], 1, "more than the 60 positions"),
        (&["--positions", "4"], 1, "5 to 49 positions, not 4"),
        (&["--positions", "50"], 1, "5 to 49 positions, not 50"),
        (&["--positions", "0"], 1, "0 is not in"),
    ] {
        let mut args = vec!["fit", "-i", "run/damageprofiler-rs.json", "-o", "x"];
        args.extend(options);
        let output = run(&directory, &args);
        assert_eq!(output.status.code(), Some(code), "{options:?}");
        let messages = String::from_utf8_lossy(&output.stderr);
        assert!(messages.contains(message), "{messages}");
    }
    let output = run(&directory, &["fit", "-i", "none.json", "-o", "x"]);
    assert_eq!(output.status.code(), Some(2));
    assert!(!directory.join("x").exists());
    fit(&directory, &["--positions", "60", "--nicks", "raw"]);
}

/// The ends of the intervals that `uniroot` and `nlminb` of R 4.6.2 find for
/// the first run of `the_estimates_are_those_that_r_finds`.
#[test]
fn the_intervals_are_those_that_r_finds() {
    let directory = work("intervals-against-r");
    let (reads, reference) = (fixture("simulated.sam"), fixture("simulated.fa"));
    profile(&directory, &["-i", &reads, "-r", &reference]);
    fit(&directory, &[]);
    let expected = [
        ("theta", 0.003354306, 0.006658475),
        ("rho", 0.7973581, 1.716407),
        ("delta_d", 0.01795441, 0.0417321),
        ("delta_s", 0.9624834, 1.0),
        ("lambda", 0.2414271, 0.2892416),
    ];
    let rows = rows(&directory);
    assert_eq!(rows.len(), expected.len());
    for ((_, name, [_, lower, upper]), (theirs, from, to)) in rows.iter().zip(expected) {
        assert_eq!(name, theirs);
        assert!((lower - from).abs() < 1e-5 * from, "{name} {lower}");
        assert!((upper - to).abs() < 1e-5 * to, "{name} {upper}");
    }
}

#[test]
fn a_smaller_window_is_fitted_whole() {
    let directory = work("window");
    let (reads, reference) = (fixture("simulated.sam"), fixture("simulated.fa"));
    profile(
        &directory,
        &["-i", &reads, "-r", &reference, "--window", "8"],
    );
    fit(&directory, &[]);
    assert_eq!(json(&directory)["settings"]["positions"], 8);
}
