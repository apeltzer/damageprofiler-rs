//! `fit`: the parameters of the damage model from the summary file of
//! `profile`.

use std::collections::BTreeMap;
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
    for (options, names) in [
        (
            &["--mcmc", "--emit", "mapdamage-2.2.3"][..],
            &["theta", "rho", "delta_d", "delta_s", "lambda"][..],
        ),
        (
            &["--jukes-cantor", "--different-overhangs"],
            &["theta", "delta_d", "delta_s", "lambda", "lambda_right"],
        ),
    ] {
        let messages = fit(&directory, options);
        assert!(messages.contains("nothing to fit in 1 of 1"), "{messages}");
        assert_eq!(
            messages.contains("no files of mapDamage"),
            names[1] == "rho"
        );
        let rows = rows(&directory);
        assert_eq!(rows.len(), names.len());
        for ((group, parameter, [estimate, lower, upper]), name) in rows.iter().zip(names) {
            assert_eq!((group.as_str(), parameter.as_str()), ("all", *name));
            assert!(estimate.is_nan());
            let most = if ["theta", "rho"].contains(name) {
                f64::INFINITY
            } else {
                1.0
            };
            assert_eq!((*lower, *upper), (0.0, most), "{name}");
        }
        let decay = fs::read_to_string(directory.join("fit/decay.tsv")).expect("decay.tsv");
        assert_eq!(
            decay.lines().nth(1),
            Some("all\t0\t0\t0\tNA\t0\t1\tNA\t0\t1\tNA\t0\t1\tNA\tNA\tNA\tNA")
        );
        let stratum = &json(&directory)["strata"][0];
        assert!(stratum["log_likelihood"].is_null());
        assert_eq!(stratum["parameters"]["delta_s"]["upper"], 1.0);
        assert!(stratum["parameters"]["delta_s"]["estimate"].is_null());
        assert!(stratum["decay"]["p_value"].is_null());
        assert_eq!(stratum.get("posterior").is_some(), names[1] == "rho");
        assert!(stratum["posterior"].is_null() && stratum["correction"].is_null());
        assert!(!directory.join("fit/compat").exists());
    }
    // What prior distributions alone would say is not in the files.
    assert_eq!(
        fs::read_to_string(directory.join("fit/posterior.tsv"))
            .expect("posterior.tsv")
            .lines()
            .count(),
        1
    );
}

/// A SAM file of reads without a difference from the reference, each a name of
/// a reference sequence and the bases.
fn unchanged_reads(directory: &Path, reads: &[(&str, &str)]) {
    let mut names: Vec<&str> = reads.iter().map(|read| read.0).collect();
    names.dedup();
    let mut text = String::new();
    for name in names {
        text += &format!("@SQ\tSN:{name}\tLN:1000\n");
    }
    for (index, (name, bases)) in reads.iter().enumerate() {
        let n = bases.len();
        text += &format!("r{index}\t0\t{name}\t1\t30\t{n}M\t*\t0\t0\t{bases}\t*\tMD:Z:{n}\n");
    }
    fs::write(directory.join("reads.sam"), text).expect("a file");
}

#[test]
fn a_group_without_a_base_that_shows_damage_is_no_test() {
    let directory = work("no-damageable-base");
    unchanged_reads(
        &directory,
        &[
            ("at", "ATTATAATTATTAATATTAATTAA"),
            ("both", "ACGTACGGTACCATGCATGACCGT"),
            ("other", "CCGTACGGAACCATGCATGACCGT"),
        ],
    );
    profile(&directory, &["-i", "reads.sam", "--by", "reference"]);
    let messages = fit(&directory, &[]);
    assert!(
        messages.contains("exclude no value of some parameter in 4 of 4"),
        "{messages}"
    );
    let decays = decays(&directory);
    assert_eq!(decays["at"]["covered"], 0.0);
    for column in ["amplitude", "background", "constant", "p_value", "q_value"] {
        assert!(decays["at"][column].is_nan(), "{column}");
    }
    assert_eq!(decays["both"]["constant"], 0.0);
    assert_eq!(decays["both"]["q_value"], 1.0);
    // The model still learns from its other bases.
    let rows = rows(&directory);
    assert_eq!(rows.len(), 4 * 5);
    let of = |parameter: &str| {
        let row = rows.iter().find(|row| row.0 == "at" && row.1 == parameter);
        row.expect("a row").2
    };
    assert_eq!(of("theta")[0], 0.0);
    assert!(of("theta")[2] < 2.0);
    for parameter in ["delta_d", "delta_s", "lambda"] {
        assert!(of(parameter)[0].is_nan(), "{parameter}");
        assert_eq!(of(parameter)[1..], [0.0, 1.0], "{parameter}");
    }
}

/// Reads that happen to lack a base are too few, which is no error. A
/// reference that lacks one is.
#[test]
fn reads_without_one_of_the_bases_are_too_few() {
    let directory = work("no-g");
    let read = "ACCTTACATTACCATA";
    unchanged_reads(&directory, &[("c", read)]);
    profile(&directory, &["-i", "reads.sam"]);
    let messages = fit(&directory, &[]);
    assert!(messages.contains(" 0 G and "), "{messages}");
    assert!(messages.contains("--jukes-cantor"), "{messages}");
    assert!(rows(&directory).iter().all(|row| row.2[0].is_nan()));
    assert!(decays(&directory)["all"]["covered"] > 0.0);
    let messages = fit(&directory, &["--jukes-cantor"]);
    assert!(!messages.contains("nothing to fit"), "{messages}");
    assert_eq!(rows(&directory)[0].2[0], 0.0);

    let sequence = read.to_owned() + &"A".repeat(1000 - read.len());
    fs::write(directory.join("c.fa"), format!(">c\n{sequence}\n")).expect("a file");
    profile(&directory, &["-i", "reads.sam", "-r", "c.fa"]);
    let output = run(
        &directory,
        &["fit", "-i", "run/damageprofiler-rs.json", "-o", "x"],
    );
    assert_eq!(output.status.code(), Some(2));
    let messages = String::from_utf8_lossy(&output.stderr);
    assert!(messages.contains("needs all four bases"), "{messages}");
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

/// The rows of `posterior.tsv` of all reads: the parameter, and mean, sd,
/// median, lower, upper, effective draws and acceptance.
fn posterior(directory: &Path) -> Vec<(String, Vec<f64>)> {
    let text = fs::read_to_string(directory.join("fit/posterior.tsv")).expect("posterior.tsv");
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some(
            "stratum\treads\tparameter\tmean\tsd\tmedian\tlower\tupper\teffective_draws\tacceptance"
        )
    );
    lines
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .filter(|fields| fields[0] == "all")
        .map(|fields| {
            let numbers = fields[3..].iter().map(|n| n.parse().expect("a number"));
            (fields[2].to_owned(), numbers.collect())
        })
        .collect()
}

/// Twenty runs of mapDamage 2.2.3 with each setting, which sets no seed
/// (`tests/fixtures/mcmc/record.sh`). The mean, the standard deviation and the
/// ends of the central 95% have to be as near to the mean of its runs as
/// chance allows: four standard errors of both sides together.
///
/// Its HKY85 matrix is transposed (D-38), which moves theta and rho on these
/// reads by about 1%, so for that setting they are given that much more.
#[test]
fn the_posterior_distribution_is_that_of_mapdamage() {
    let directory = work("mcmc-against-mapdamage");
    let (reads, reference) = (fixture("simulated.sam"), fixture("simulated.fa"));
    profile(&directory, &["-i", &reads, "-r", &reference]);
    let recorded = fs::read_to_string(fixture("mcmc/runs.tsv")).expect("runs.tsv");
    let runs: Vec<Vec<&str>> = recorded
        .lines()
        .skip(1)
        .map(|line| line.split('\t').collect())
        .collect();
    // The chain of --var-disp is slow, so ours is three times as long there.
    let slow = ["--jukes-cantor", "--var-disp", "--iter", "150000"];
    let apart = ["--jukes-cantor", "--different-overhangs"];
    for (setting, options, parameters, times) in [
        ("jukes-cantor", &["--jukes-cantor"][..], 4, 1.0),
        ("hky85", &[], 5, 1.0),
        ("diff-hangs", &apart, 5, 1.0),
        ("var-disp", &slow, 5, 3.0),
    ] {
        let mut all = vec!["--mcmc"];
        all.extend(options);
        fit(&directory, &all);
        let ours = posterior(&directory);
        assert_eq!(ours.len(), parameters, "{setting}");
        corrections_agree(&directory, setting);
        for (name, numbers) in ours {
            let theirs = match name.as_str() {
                "theta" => "Theta",
                "rho" => "Rho",
                "delta_d" => "DeltaD",
                "delta_s" => "DeltaS",
                "lambda" => "Lambda",
                "lambda_right" => "LambdaRight",
                "dispersion" => "LambdaDisp",
                other => panic!("{other}"),
            };
            let of_runs = |column: usize| -> Vec<f64> {
                runs.iter()
                    .filter(|run| run[0] == setting && run[2] == theirs)
                    .map(|run| run[column].parse().expect("a number"))
                    .collect()
            };
            let spread = numbers[1];
            // Ours: mean 0, sd 1, lower 3, upper 4. Theirs: 3, 4, 6, 8.
            for (what, ours, column) in [
                ("mean", numbers[0], 3),
                ("sd", numbers[1], 4),
                ("lower", numbers[3], 6),
                ("upper", numbers[4], 8),
            ] {
                let values = of_runs(column);
                assert_eq!(values.len(), 20, "{setting} {theirs}");
                let mean = values.iter().sum::<f64>() / 20.0;
                let variance = values.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / 19.0;
                // A run of ours is as unsure as one of theirs, if as long.
                let error = (variance * (1.0 / times + 1.0 / 20.0)).sqrt();
                let transposed = if setting == "hky85" && matches!(theirs, "Theta" | "Rho") {
                    0.02 * mean
                } else {
                    0.0
                };
                assert!(
                    (ours - mean).abs() < 4.0 * error + transposed,
                    "{setting} {name} {what}: {ours}, not {mean} +- {error}"
                );
                // That is a strict test only if the error is small. The ends
                // with --var-disp scatter widely between the runs of
                // mapDamage, so there they are a weak one.
                let weak = setting == "var-disp" && matches!(what, "lower" | "upper");
                assert!(
                    weak || error < 0.25 * spread,
                    "{setting} {name} {what}: {error}"
                );
            }
        }
    }
}

/// The rows of `correction.tsv` of all reads: the end, the position from it,
/// and the probabilities for C>T and G>A.
fn corrections(directory: &Path) -> Vec<(String, i64, [f64; 2])> {
    let text = fs::read_to_string(directory.join("fit/correction.tsv")).expect("correction.tsv");
    let mut lines = text.lines();
    assert_eq!(lines.next(), Some("stratum\tend\tposition\tC>T\tG>A"));
    lines
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .filter(|fields| fields[0] == "all")
        .map(|fields| {
            let numbers = [3, 4].map(|at| fields[at].parse().expect("a number"));
            let position = fields[2].parse().expect("a position");
            (fields[1].to_owned(), position, numbers)
        })
        .collect()
}

/// The probabilities that a substitution is damage, against the means over
/// the runs of mapDamage. It draws each parameter on its own (D-43), which its
/// own chains show to move them by up to 0.003, or 0.0052 with `--var-disp`.
/// With HKY85, its transposed matrix (D-38) moves them by up to 0.017 with the
/// same draws, and theta and rho differ too.
fn corrections_agree(directory: &Path, setting: &str) {
    let most = match setting {
        "hky85" => 0.025,
        "var-disp" => 0.007,
        _ => 0.004,
    };
    let recorded = fs::read_to_string(fixture("mcmc/correct_prob.tsv")).expect("a table");
    let theirs: Vec<Vec<&str>> = recorded
        .lines()
        .map(|line| line.split('\t').collect())
        .filter(|fields: &Vec<&str>| fields[0] == setting)
        .collect();
    let ours = corrections(directory);
    assert_eq!((ours.len(), theirs.len()), (24, 24), "{setting}");
    for (end, position, numbers) in ours {
        let signed = if end == "5p" { position } else { -position };
        let row = theirs
            .iter()
            .find(|row| row[1] == signed.to_string())
            .expect("the position");
        for (ours, column) in numbers.into_iter().zip([2, 4]) {
            let mean: f64 = row[column].parse().expect("a number");
            assert!(
                (ours - mean).abs() < most,
                "{setting} {end} {position}: {ours}, not {mean}"
            );
        }
    }
}

/// Options for a chain that is quick.
const SHORT: [&str; 7] = ["--mcmc", "--iter", "500", "--burn", "100", "--adjust", "3"];

fn short(directory: &Path, more: &[&str]) -> String {
    let mut all = SHORT.to_vec();
    all.extend(more);
    fit(directory, &all)
}

#[test]
fn a_seed_gives_the_same_draws_with_any_number_of_threads() {
    let directory = work("seeds");
    let reads = fixture("kinds/mixed.bam");
    profile(&directory, &["-i", &reads, "--by", "read-group"]);
    let read = |name: &str| fs::read_to_string(directory.join("fit").join(name)).expect("a file");
    short(&directory, &["--seed", "4"]);
    let (table, document) = (read("posterior.tsv"), read("fit.json"));
    let correction = read("correction.tsv");
    assert!(table.lines().count() > 6, "groups too");
    assert!(correction.lines().count() > 25, "groups too");
    short(&directory, &["--seed", "4", "--threads", "3"]);
    assert_eq!(
        (read("posterior.tsv"), read("fit.json")),
        (table.clone(), document)
    );
    assert_eq!(read("correction.tsv"), correction);
    short(&directory, &["--seed", "5"]);
    assert_ne!(read("posterior.tsv"), table);
}

#[test]
fn the_files_of_mapdamage_hold_the_draws() {
    let directory = work("mapdamage-files");
    let (reads, reference) = (fixture("simulated.sam"), fixture("simulated.fa"));
    profile(&directory, &["-i", &reads, "-r", &reference]);
    let warnings = short(
        &directory,
        &[
            "--different-overhangs",
            "--var-disp",
            "--emit",
            "mapdamage-2.2.3",
        ],
    );
    assert!(warnings.contains("effective_draws"), "{warnings}");
    let folder = directory.join("fit/compat/mapdamage/results_simulated");
    let read = |name: &str| fs::read_to_string(folder.join(name)).expect("a file");
    let columns = "\"\",\"Theta\",\"DeltaD\",\"DeltaS\",\"Lambda\",\"Rho\",\"LambdaRight\",\"LambdaDisp\",\"LogLik\"";
    let draws = read("Stats_out_MCMC_iter.csv");
    assert_eq!(draws.lines().next(), Some(columns));
    assert_eq!(draws.lines().count(), 501);
    let summary = read("Stats_out_MCMC_iter_summ_stat.csv");
    assert_eq!(summary.lines().next(), Some(columns));
    // The mean of the first column is that of posterior.tsv.
    let mean: f64 = summary
        .lines()
        .nth(1)
        .expect("the mean")
        .split(',')
        .nth(1)
        .expect("theta")
        .parse()
        .expect("a number");
    let ours = posterior(&directory)[0].1[0];
    assert!((mean - ours).abs() < 1e-5 * ours, "{mean} {ours}");
    // The three forms of the probabilities that a substitution is damage.
    let table = read("Stats_out_MCMC_correct_prob.csv");
    let mut lines = table.lines();
    assert_eq!(lines.next(), Some("\"\",\"Position\",\"C.T\",\"G.A\""));
    let theirs: Vec<Vec<f64>> = lines
        .map(|line| {
            line.split(',')
                .skip(1)
                .map(|n| n.parse().expect("a number"))
        })
        .map(Iterator::collect)
        .collect();
    let positions: Vec<f64> = theirs.iter().map(|row| row[0]).collect();
    let expected: Vec<f64> = (1..=12).chain(-12..=-1).map(f64::from).collect();
    assert_eq!(positions, expected);
    let object = &json(&directory)["strata"][0]["correction"];
    let ours = corrections(&directory);
    assert_eq!(ours.len(), 24);
    for (end, position, numbers) in ours {
        let row = if end == "5p" {
            position - 1
        } else {
            24 - position
        } as usize;
        for (at, (ours, kind)) in numbers.into_iter().zip(["C>T", "G>A"]).enumerate() {
            assert!(
                (theirs[row][at + 1] - ours).abs() <= 1e-5 * ours,
                "{end} {position}"
            );
            assert_eq!(object[&end][kind][position as usize - 1], ours);
        }
    }
    for name in [
        "Stats_out_MCMC_trace.pdf",
        "Stats_out_MCMC_hist.pdf",
        "Stats_out_MCMC_post_pred.pdf",
    ] {
        let pdf = fs::read(folder.join(name)).expect("a plot");
        assert!(pdf.starts_with(b"%PDF-1.4"));
    }
    let parameters = &json(&directory)["strata"][0]["posterior"];
    assert_eq!(parameters.as_object().expect("an object").len(), 7);
}

#[test]
fn one_end_can_be_fitted_alone() {
    let directory = work("one-end");
    let (reads, reference) = (fixture("simulated.sam"), fixture("simulated.fa"));
    profile(&directory, &["-i", &reads, "-r", &reference]);
    let mut seen = Vec::new();
    for ends in ["both", "5p", "3p"] {
        fit(&directory, &["--ends", ends]);
        assert_eq!(json(&directory)["settings"]["ends"], ends);
        let rows = rows(&directory);
        seen.push(rows);
    }
    // The probabilities are those of that end, counted from it.
    for ends in ["5p", "3p"] {
        short(&directory, &["--ends", ends, "--emit", "mapdamage-2.2.3"]);
        let ours = corrections(&directory);
        assert!(ours.iter().map(|row| row.1).eq(1..=12));
        assert!(ours.iter().all(|row| row.0 == ends), "{ours:?}");
        let damage = usize::from(ends == "3p");
        assert!(
            ours[0].2[damage] > 0.98 && ours[11].2[damage] < 0.98,
            "{ours:?}"
        );
        let object = &json(&directory)["strata"][0]["correction"];
        assert_eq!(object.as_object().expect("an object").len(), 1);
        let folder = directory.join("fit/compat/mapdamage/results_simulated");
        let table =
            fs::read_to_string(folder.join("Stats_out_MCMC_correct_prob.csv")).expect("the table");
        let first = if ends == "5p" {
            "\"1\",1,"
        } else {
            "\"1\",-12,"
        };
        assert!(table.lines().nth(1).expect("a row").starts_with(first));
    }
    // With fixed nicks, the damage of the 3' end is G>A.
    fit(&directory, &["--ends", "3p", "--nicks", "fixed"]);
    let fixed = rows(&directory);
    assert!(fixed[3].1 == "delta_s" && fixed[3].2[1] > 0.5, "{fixed:?}");
    // The reads were drawn with the same parameters at both ends.
    for one in &seen[1..] {
        assert_ne!(one, &seen[0]);
        for ((_, name, [_, lower, upper]), (_, _, [both, _, _])) in one.iter().zip(&seen[0]) {
            assert!(lower <= both && both <= upper, "{name}: {both}");
        }
    }
    let output = run(
        &directory,
        &[
            "fit",
            "-i",
            "run/damageprofiler-rs.json",
            "-o",
            "fit",
            "--ends",
            "5p",
            "--different-overhangs",
        ],
    );
    assert_eq!(output.status.code(), Some(1));
    // The options of the chain need the chain.
    let output = run(
        &directory,
        &[
            "fit",
            "-i",
            "run/damageprofiler-rs.json",
            "-o",
            "fit",
            "--seed",
            "3",
        ],
    );
    assert_eq!(output.status.code(), Some(1));
}

/// The rows of `decay.tsv` by group, each by column; NaN for `NA`.
fn decays(directory: &Path) -> BTreeMap<String, BTreeMap<String, f64>> {
    let text = fs::read_to_string(directory.join("fit/decay.tsv")).expect("decay.tsv");
    let mut lines = text.lines().map(|line| line.split('\t'));
    let header: Vec<&str> = lines.next().expect("a header").skip(1).collect();
    lines
        .map(|mut fields| {
            let name = fields.next().expect("a name").to_owned();
            let numbers = fields.map(|field| match field {
                "NA" => f64::NAN,
                field => field.parse().expect("a number"),
            });
            let columns = header.iter().map(|&column| column.to_owned());
            (name, columns.zip(numbers).collect())
        })
        .collect()
}

/// PyDamage 1.0 fits the same curve to the 5' end, by least squares and not by
/// maximum likelihood, and tests it with the likelihoods of its fits
/// (`tests/golden/pydamage`). Its numbers have three decimals.
#[test]
fn the_decay_is_that_of_pydamage() {
    let directory = work("decay-against-pydamage");
    let reads = fixture("decay/decay.bam");
    profile(
        &directory,
        &["-i", &reads, "--by", "reference", "--window", "30"],
    );
    for positions in ["12", "30"] {
        fit(&directory, &["--ends", "5p", "--positions", positions]);
        let ours = decays(&directory);
        let path = format!("../golden/pydamage/decay-w{positions}/expected/pydamage_results.csv");
        let theirs = fs::read_to_string(fixture(&path)).expect("the table of PyDamage");
        let mut lines = theirs.lines().map(|line| line.split(','));
        let header: Vec<&str> = lines.next().expect("a header").collect();
        let mut seen = 0;
        for fields in lines {
            let fields: BTreeMap<&str, &str> = header.iter().copied().zip(fields).collect();
            let theirs = |column: &str| -> f64 { fields[column].parse().expect("a number") };
            let name = fields["reference"];
            let ours = &ours[name];
            let what = format!("{name}, {positions} positions: {ours:?} {fields:?}");
            assert_eq!(ours["reads"], theirs("nb_reads_aligned"), "{what}");
            // A higher likelihood of the curve gives a lower p-value, but for
            // the constant, which is fitted by least squares there too.
            let p = theirs("pvalue") - ours["p_value"];
            assert!((-0.002..0.02).contains(&p), "{what}");
            assert!((ours["q_value"] - theirs("qvalue")).abs() < 0.04, "{what}");
            assert_eq!(ours["q_value"] < 0.05, theirs("qvalue") < 0.05, "{what}");
            assert!(
                (ours["constant"] - theirs("null_model_p0")).abs() < 0.01,
                "{what}"
            );
            // Least squares give the positions other weights, so its estimates
            // have errors of their own, which it reports as `stdev`.
            if ours["amplitude_lower"] > 0.0 {
                let within = |name: &str, value: f64, error: f64| {
                    let lower = ours[&format!("{name}_lower")] - 2.0 * error;
                    let upper = ours[&format!("{name}_upper")] + 2.0 * error;
                    assert!(lower <= value && value <= upper, "{name} {what}");
                };
                let [near, far, decay] = ["pmax", "pmin", "p"].map(|name| {
                    let column = format!("damage_model_{name}");
                    (theirs(&column), theirs(&format!("{column}_stdev")))
                });
                within("amplitude", near.0 - far.0, near.1);
                within("decay", decay.0, decay.1);
                within("background", far.0, far.1);
            }
            seen += 1;
        }
        assert_eq!(seen, 13);
        assert_eq!(ours.len(), 14, "and all reads");
    }
}

/// `tests/fixtures/make_decay.py` has the numbers the reads were drawn with.
#[test]
fn the_decay_is_that_of_the_simulation() {
    let directory = work("decay-of-the-simulation");
    let reads = fixture("decay/decay.bam");
    profile(&directory, &["-i", &reads, "--by", "reference"]);
    fit(&directory, &["--threads", "3"]);
    let ours = decays(&directory);
    for (name, amplitude, decay, background) in [
        ("strong_400", 0.4, 0.3, 0.01),
        ("medium_300", 0.2, 0.3, 0.01),
        ("weak_300", 0.08, 0.4, 0.01),
        ("slow_200", 0.3, 0.1, 0.0),
        ("steep_200", 0.3, 0.9, 0.01),
        ("strong_40", 0.4, 0.3, 0.01),
    ] {
        let row = &ours[name];
        assert!(row["q_value"] < 0.001, "{name} {row:?}");
        for (what, value) in [
            ("amplitude", amplitude),
            ("decay", decay),
            ("background", background),
        ] {
            let (lower, upper) = (format!("{what}_lower"), format!("{what}_upper"));
            assert!(
                row[&lower] <= value && value <= row[&upper],
                "{name} {what} {row:?}"
            );
        }
    }
    for name in [
        "none_400",
        "none_200",
        "none_40",
        "none_10",
        "clean_100",
        "rising",
    ] {
        assert!(ours[name]["p_value"] > 0.05, "{name}");
        assert_eq!(ours[name]["amplitude_lower"], 0.0, "{name}");
        // Any decay is as good, so there is no estimate of it.
        let row = &ours[name];
        assert_eq!((row["decay_lower"], row["decay_upper"]), (0.0, 1.0));
        assert!(row["decay"].is_nan(), "{name}");
    }
    // All reads are tested, but not among the groups.
    assert!(ours["all"]["p_value"] < 1e-50 && ours["all"]["q_value"].is_nan());
    let smallest = ours["strong_400"].clone();
    assert!((smallest["q_value"] / smallest["p_value"] - 13.0).abs() < 1e-3);

    // The same in fit.json, with null for NA.
    let document = json(&directory);
    for stratum in document["strata"].as_array().expect("a list") {
        let name = stratum["name"].as_str().expect("a name");
        let (row, decay) = (&ours[name], &stratum["decay"]);
        let same = |value: &Value, expected: f64| match value.as_f64() {
            Some(value) => assert!((value - expected).abs() <= 1e-9 * expected, "{name}"),
            None => assert!(value.is_null() && expected.is_nan(), "{name}"),
        };
        for column in [
            "covered",
            "damaged",
            "constant",
            "statistic",
            "p_value",
            "q_value",
        ] {
            same(&decay[column], row[column]);
        }
        for column in ["amplitude", "decay", "background"] {
            same(&decay[column]["estimate"], row[column]);
            same(&decay[column]["lower"], row[&format!("{column}_lower")]);
            same(&decay[column]["upper"], row[&format!("{column}_upper")]);
        }
    }
}

/// The substitutions of the decay are the damage of the kind of library.
#[test]
fn the_decay_follows_the_library_and_the_ends() {
    let directory = work("decay-of-a-library");
    let reads = fixture("library.sam");
    for library in [
        ["ds", "none"],
        ["ss", "none"],
        ["ds", "half"],
        ["ds", "full"],
    ] {
        profile(
            &directory,
            &[
                "-i",
                &reads,
                "--library",
                library[0],
                "--treatment",
                library[1],
            ],
        );
        let text = fs::read_to_string(directory.join("run/damageprofiler-rs.json")).expect("a run");
        let run: Value = serde_json::from_str(&text).expect("JSON");
        let first = |end: &str| {
            let value = &run["strata"][0]["deamination"][end]["frequencies"][0];
            value
                .as_f64()
                .unwrap_or_else(|| panic!("a frequency: {}", run["strata"][0]["deamination"]))
        };
        for end in ["5p", "3p"] {
            fit(
                &directory,
                &[
                    "--ends",
                    end,
                    "--positions",
                    "1",
                    "--nicks",
                    if library[0] == "ss" {
                        "smoothed"
                    } else {
                        "raw"
                    },
                ],
            );
            let constant = decays(&directory)["all"]["constant"];
            assert!((constant - first(end)).abs() < 1e-5, "{library:?} {end}");
        }
    }
}

/// A table of `tests/validation/fits`, each row by the names of the columns.
fn validation(name: &str) -> Vec<BTreeMap<String, String>> {
    let path = fixture("../validation/fits").to_owned() + "/" + name;
    let text = fs::read_to_string(path).expect("a table");
    let mut lines = text.lines().map(|line| line.split('\t').map(str::to_owned));
    let header: Vec<String> = lines.next().expect("a header").collect();
    lines
        .map(|fields| header.iter().cloned().zip(fields).collect())
        .collect()
}

/// The rate at which 1% of the bases differ after Jukes and Cantor:
/// -ln(1 - 0.01 / 0.75).
const THETA: f64 = 0.013_423_020_332_140_661;

/// Reads that gargammel 1.3.1 damaged with known parameters, and what
/// mapDamage 2.2.3, ngsBriggs, metaDMG 0.5.4 and PyDamage 1.0 make of them
/// (`tests/validation/fits/run.sh`).
#[test]
fn the_parameters_of_gargammel_are_found_and_other_tools_agree() {
    let recorded = validation("results.tsv");
    // Estimate, lower and upper end; NaN where a tool gives none.
    let theirs = |scenario: &str, tool: &str, parameter: &str| -> [f64; 3] {
        let row = recorded
            .iter()
            .find(|row| {
                row["scenario"] == scenario && row["tool"] == tool && row["parameter"] == parameter
            })
            .unwrap_or_else(|| panic!("{scenario} {tool} {parameter}"));
        ["estimate", "lower", "upper"].map(|column| row[column].parse().unwrap_or(f64::NAN))
    };
    let scenarios = validation("scenarios.tsv");
    assert_eq!(scenarios.len(), 6);
    let check = |scenario: &BTreeMap<String, String>| {
        let name = scenario["name"].as_str();
        let number = |column: &str| -> f64 { scenario[column].parse().expect("a number") };
        let directory = work(&format!("validation-{name}"));
        fs::create_dir_all(directory.join("run")).expect("directory made");
        fs::copy(
            fixture(&format!("../validation/fits/{name}.json")),
            directory.join("run/damageprofiler-rs.json"),
        )
        .expect("a copy");
        fit(&directory, &["--jukes-cantor", "--mcmc"]);
        let damaged = number("delta_s") > 0.0;
        assert_eq!(scenario["differ"], "0.01", "which THETA belongs to");
        for (group, parameter, [estimate, lower, upper]) in rows(&directory) {
            assert_eq!(group, "all");
            let truth = if parameter == "theta" {
                THETA
            } else {
                number(&parameter)
            };
            let what = format!("{name} {parameter}: {estimate} [{lower}, {upper}], not {truth}");
            if parameter == "theta" {
                // The nick frequencies of mapDamage's model leave too little
                // for it, by about 2% here, which is more than the interval
                // with 100,000 reads allows for (decision 0031).
                let far = (estimate - truth).abs();
                assert!(far < 0.0006 || (lower <= truth && truth <= upper), "{what}");
            } else {
                assert!(lower <= truth && truth <= upper, "{what}");
            }
            // Without damage nothing is known of the overhangs.
            let open = !damaged && ["delta_s", "lambda"].contains(&parameter.as_str());
            assert_eq!(estimate.is_nan(), open, "{what}");
            if damaged && number("reads") >= 100_000.0 {
                // The tolerance of the plan (OP-11).
                assert!((estimate - truth).abs() < 0.01, "{what}");
            }
            if damaged && parameter != "theta" {
                let [_, low, high] = theirs(name, "ngsbriggs", &parameter);
                assert!(
                    lower <= high && low <= upper,
                    "ngsBriggs: {what} {low} {high}"
                );
            }
        }
        // One run of each chain, 50,000 draws.
        for (parameter, numbers) in posterior(&directory) {
            let [mean, ..] = theirs(name, "mapdamage", &parameter);
            let (ours, sd) = (numbers[0], numbers[1]);
            assert!(
                (ours - mean).abs() < 0.25 * sd,
                "{name} {parameter}: {ours} {mean} {sd}"
            );
        }
        let decay = &decays(&directory)["all"];
        for (parameter, tolerance) in [("amplitude", 0.015), ("decay", 0.05), ("background", 0.01)]
        {
            let ours = decay[parameter];
            if parameter == "decay" && !damaged {
                assert!(ours.is_nan(), "{name}: {ours}");
                continue;
            }
            let [metadmg, ..] = theirs(name, "metadmg", parameter);
            assert!(
                (ours - metadmg).abs() < 0.002,
                "{name} {parameter}: {ours} {metadmg}"
            );
            // Least squares, and the 5' end alone.
            let [pydamage, ..] = theirs(name, "pydamage", parameter);
            assert!(
                !damaged || (ours - pydamage).abs() < tolerance,
                "{name} {parameter}: {ours} {pydamage}"
            );
        }
        let [p_value, ..] = theirs(name, "pydamage", "p_value");
        assert_eq!(decay["p_value"] < 0.05, damaged, "{name}");
        assert_eq!(p_value < 0.05, damaged, "{name}");
    };
    // A thread for each, since the chains take a while.
    std::thread::scope(|scope| {
        for scenario in &scenarios {
            scope.spawn(|| check(scenario));
        }
    });
}
