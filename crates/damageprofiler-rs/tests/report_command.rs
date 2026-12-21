//! `report`: the plots and the report of a run of `profile`, drawn again from
//! its summary file.
//!
//! With the options of the run, the files have to be those that `profile`
//! wrote, byte for byte; with other options, those that `profile` would have
//! written with them. A summary file that does not fit ends the command
//! before anything is written.

#[path = "../../damageprofiler-core/tests/common/many_reads.rs"]
mod many_reads;

use std::fmt::Write as _;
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

fn work(test: &str) -> PathBuf {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("report-command")
        .join(test);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old output removed");
    }
    fs::create_dir_all(&directory).expect("directory made");
    directory
}

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

/// Runs a command of the program in `directory`, with `stdin` as standard
/// input if given.
fn run(directory: &Path, args: &[&str], stdin: Option<&Path>) -> Output {
    let mut command = Command::cargo_bin("damageprofiler-rs").expect("binary built");
    command.current_dir(directory).args(args);
    if let Some(stdin) = stdin {
        command.pipe_stdin(stdin).expect("standard input");
    }
    command.output().expect("the command runs")
}

/// The plots and the report in an output folder, by name.
fn drawn(directory: &Path) -> Vec<(String, Vec<u8>)> {
    let mut files = Vec::new();
    for name in [
        "damage.svg",
        "lengths.svg",
        "edit_distance.svg",
        "identity.svg",
    ] {
        let path = directory.join("plots").join(name);
        if let Ok(content) = fs::read(&path) {
            files.push((format!("plots/{name}"), content));
        }
    }
    if let Ok(content) = fs::read(directory.join("report.html")) {
        files.push(("report.html".to_owned(), content));
    }
    files
}

/// SAM text of 1,500 generated reads in read groups: `groups` of them,
/// read `index` in the group `index % groups`, and the first group named
/// `name`.
fn grouped_reads(directory: &Path, groups: usize, name: &str) -> String {
    let mut text = many_reads::header();
    let group_name = |group: usize| {
        if group == 0 {
            name.to_owned()
        } else {
            format!("rg{group:04}")
        }
    };
    for group in 0..groups {
        let _ = writeln!(text, "@RG\tID:{}\tSM:s{}", group_name(group), group % 3);
    }
    for (index, line) in many_reads::records(1_500).iter().enumerate() {
        // Uneven groups: some have many reads, most have few.
        let group = if index % 4 == 0 { 0 } else { index % groups };
        let _ = writeln!(text, "{line}\tRG:Z:{}", group_name(group));
    }
    let path = directory.join(format!("groups{groups}.sam"));
    fs::write(&path, text).expect("file written");
    path.to_string_lossy().into_owned()
}

/// Runs `profile` with `args` and then `report` on its summary file with
/// `options`, and checks that `report` draws what `profile` drew with
/// `options`.
fn drawn_again(
    directory: &Path,
    name: &str,
    args: &[&str],
    options: &[&str],
    stdin: Option<&Path>,
) {
    let first = format!("{name}-profile");
    let mut profile = vec!["profile"];
    profile.extend(args);
    profile.extend(["-o", &first]);
    profile.extend(options);
    let counted = run(directory, &profile, stdin);
    assert!(counted.status.success(), "{name}: {}", stderr(&counted));

    let second = format!("{name}-report");
    let summary = format!("{first}/damageprofiler-rs.json");
    let mut report = vec!["report", "-i", &summary, "-o", &second];
    report.extend(options);
    let again = run(directory, &report, None);
    assert!(again.status.success(), "{name}: {}", stderr(&again));
    assert_eq!(
        stderr(&again),
        format!("5 files written to {second}\n"),
        "{name}"
    );

    let before = drawn(&directory.join(&first));
    let after = drawn(&directory.join(&second));
    assert_eq!(before.len(), 5, "{name}");
    for ((name_before, before), (name_after, after)) in before.iter().zip(&after) {
        assert_eq!(name_before, name_after);
        assert!(before == after, "{name}: {name_before} differs");
    }
    assert_eq!(
        fs::read_dir(directory.join(&second))
            .expect("a folder")
            .count(),
        2
    );
}

#[test]
fn the_plots_and_the_report_of_profile_are_drawn_again() {
    let directory = work("again");
    let regions = fixture("regions/reads.bam");
    let few = grouped_reads(&directory, 6, "rg0000");
    let many = grouped_reads(&directory, 105, "rg0000");
    let named = grouped_reads(&directory, 3, "a<b>&\"c'd");
    let cases: [(&str, Vec<String>, &[&str]); 21] = [
        ("basic", vec!["-i".into(), fixture("basic.sam")], &[]),
        ("flags", vec!["-i".into(), fixture("flags.sam")], &[]),
        (
            "reference",
            vec![
                "-i".into(),
                fixture("basic_chrT_no_md.sam"),
                "-r".into(),
                fixture("chrT.fa"),
            ],
            &[],
        ),
        (
            "by-reference",
            vec![
                "-i".into(),
                fixture("prefix_refs.sam"),
                "--by".into(),
                "reference".into(),
            ],
            &["--title", "Refs & <more>"],
        ),
        (
            "window",
            vec![
                "-i".into(),
                fixture("indels.sam"),
                "--window".into(),
                "10".into(),
            ],
            &["--plot-positions", "7", "--ymax", "0.25"],
        ),
        (
            "fewer",
            vec![
                "-i".into(),
                few.clone(),
                "--by".into(),
                "read-group,sample".into(),
                "--subsample".into(),
                "0.3".into(),
                "--seed".into(),
                "5".into(),
                "--max-reads".into(),
                "300".into(),
            ],
            &[],
        ),
        (
            "minimum",
            vec![
                "-i".into(),
                few.clone(),
                "--by".into(),
                "read-group".into(),
                "--min-reads-per-stratum".into(),
                "200".into(),
            ],
            &[],
        ),
        (
            "regions",
            vec![
                "-i".into(),
                regions.clone(),
                "--regions".into(),
                fixture("regions/sites.bed"),
            ],
            &[],
        ),
        (
            "references",
            vec![
                "-i".into(),
                regions,
                "--references".into(),
                "chrC,chrB".into(),
                "--by".into(),
                "reference".into(),
            ],
            &[],
        ),
        (
            "header-only",
            vec!["-i".into(), fixture("header_only.sam")],
            &[],
        ),
        (
            "many-groups",
            vec!["-i".into(), many, "--by".into(), "read-group".into()],
            &["--plot-positions", "12"],
        ),
        (
            "names",
            vec!["-i".into(), named, "--by".into(), "read-group".into()],
            &["--title", "\"Sample\" 's <1>"],
        ),
        (
            "softclip",
            vec![
                "-i".into(),
                fixture("softclip.sam"),
                "--window".into(),
                "300".into(),
            ],
            &["--plot-positions", "300"],
        ),
        (
            "filtered",
            [
                "-i",
                &few,
                "--by",
                "read-group",
                "--exclude-flags",
                "unmapped,dup",
                "--require-flags",
                "reverse",
                "--min-mapq",
                "37",
                "--only-merged",
                "--min-length",
                "30",
                "--max-length",
                "200",
                "--min-baseq",
                "20",
            ]
            .map(String::from)
            .to_vec(),
            &[],
        ),
        (
            "one-position",
            vec![
                "-i".into(),
                fixture("basic.sam"),
                "--window".into(),
                "1".into(),
            ],
            &[],
        ),
        // The damage of other kinds of library, in the tiles, the table of
        // the groups and the table of the frequencies.
        (
            "single-stranded-full",
            [
                "-i",
                &fixture("library.sam"),
                "-r",
                &fixture("library.fa"),
                "--library",
                "ss",
                "--treatment",
                "full",
                "--by",
                "reference",
            ]
            .map(String::from)
            .to_vec(),
            &[],
        ),
        (
            "half",
            ["-i", &fixture("library.sam"), "--treatment", "half"]
                .map(String::from)
                .to_vec(),
            &[],
        ),
        // The reads of pairs, as ends of their fragments and as molecules.
        (
            "pairs",
            ["-i", &fixture("library_pairs.sam")]
                .map(String::from)
                .to_vec(),
            &[],
        ),
        (
            "pairs-as-reads",
            ["-i", &fixture("library_pairs.sam"), "--pairs", "reads"]
                .map(String::from)
                .to_vec(),
            &[],
        ),
        // Reference positions taken as N.
        (
            "mask",
            [
                "-i",
                &fixture("library.sam"),
                "--mask-bed",
                &fixture("mask/library_mask.bed"),
            ]
            .map(String::from)
            .to_vec(),
            &[],
        ),
        // Groups whose damage shows another kind of library.
        (
            "pattern",
            ["-i", &fixture("kinds/mixed.bam"), "--by", "read-group"]
                .map(String::from)
                .to_vec(),
            &[],
        ),
    ];
    for (name, args, options) in &cases {
        let args: Vec<&str> = args.iter().map(String::as_str).collect();
        drawn_again(&directory, name, &args, options, None);
    }
    // Standard input: the title is `standard input`, as in the run.
    let input = PathBuf::from(fixture("basic.sam"));
    drawn_again(&directory, "stdin", &["-i", "-"], &[], Some(&input));
}

#[test]
fn other_options_draw_what_profile_would_have_drawn() {
    let directory = work("other");
    let input = fixture("prefix_refs.sam");
    let plain = run(
        &directory,
        &["profile", "-i", &input, "--by", "reference", "-o", "plain"],
        None,
    );
    assert!(plain.status.success(), "{}", stderr(&plain));
    for (index, options) in [
        &["--ymax", "0.1"][..],
        &["--plot-positions", "5", "--title", "Five"],
        &["--no-plots"],
        &["--no-report", "--ymax", "0.5"],
    ]
    .iter()
    .enumerate()
    {
        let with = format!("with-{index}");
        let mut profile = vec!["profile", "-i", &input, "--by", "reference", "-o", &with];
        profile.extend(*options);
        assert!(run(&directory, &profile, None).status.success());
        let again = format!("again-{index}");
        let mut report = vec!["report", "-i", "plain/damageprofiler-rs.json", "-o", &again];
        report.extend(*options);
        let output = run(&directory, &report, None);
        assert!(output.status.success(), "{}", stderr(&output));
        let expected = drawn(&directory.join(&with));
        assert!(!expected.is_empty());
        assert!(drawn(&directory.join(&again)) == expected, "{options:?}");
        let files = if options.contains(&"--no-plots") {
            1
        } else if options.contains(&"--no-report") {
            4
        } else {
            5
        };
        assert_eq!(
            stderr(&output),
            format!("{files} files written to {again}\n")
        );
    }

    // The summary file on standard input.
    let summary = directory.join("plain/damageprofiler-rs.json");
    let output = run(
        &directory,
        &["report", "-i", "-", "-o", "piped"],
        Some(&summary),
    );
    assert!(output.status.success(), "{}", stderr(&output));
    assert!(drawn(&directory.join("piped")) == drawn(&directory.join("plain")));
}

/// A summary file of `basic.sam`, as JSON, for changing.
fn summary_of_basic(directory: &Path) -> Value {
    let output = run(
        directory,
        &["profile", "-i", &fixture("basic.sam"), "-o", "basic"],
        None,
    );
    assert!(output.status.success(), "{}", stderr(&output));
    let text = fs::read_to_string(directory.join("basic/damageprofiler-rs.json")).expect("a file");
    serde_json::from_str(&text).expect("JSON")
}

#[test]
fn a_file_that_does_not_fit_ends_the_command_before_anything_is_written() {
    let directory = work("wrong");
    let summary = summary_of_basic(&directory);
    let output = run(
        &directory,
        &["legacy", "-i", &fixture("basic.sam"), "-o", "legacy"],
        None,
    );
    assert!(output.status.success(), "{}", stderr(&output));

    let changed = |change: &dyn Fn(&mut Value)| {
        let mut summary = summary.clone();
        change(&mut summary);
        serde_json::to_string(&summary).expect("JSON")
    };
    let entry_of = |summary: &Value, reference: &str| {
        summary["strata"][0]["counts"]
            .as_array()
            .expect("a list")
            .iter()
            .position(|entry| entry["reference"] == reference)
            .expect("an entry")
    };
    let a_entry = entry_of(&summary, "A");
    let cases: Vec<(&str, Option<String>, u8, String)> = vec![
        ("missing", None, 2, "cannot read missing.json".to_owned()),
        ("text", Some("hello".to_owned()), 2, "not JSON".to_owned()),
        (
            "list",
            Some("[1, 2]".to_owned()),
            2,
            "not a summary file of damageprofiler-rs profile: not a JSON object".to_owned(),
        ),
        (
            "other-tool",
            Some(changed(&|summary| {
                summary["tool_name"] = "mapDamage".into()
            })),
            2,
            "not a summary file of damageprofiler-rs profile: it was written by mapDamage"
                .to_owned(),
        ),
        (
            "legacy",
            Some(fs::read_to_string(directory.join("legacy/dmgprof.json")).expect("a file")),
            2,
            "not a summary file of damageprofiler-rs profile: it has no tool_name".to_owned(),
        ),
        (
            "format-2",
            Some(changed(&|summary| summary["format_version"] = "2.0".into())),
            3,
            "format version 2.0; this program reads format 1".to_owned(),
        ),
        (
            "command",
            Some(changed(&|summary| {
                summary["settings"]["command"] = "legacy".into()
            })),
            2,
            "it was written by the command legacy".to_owned(),
        ),
        (
            "short-counts",
            Some(changed(&|summary| {
                summary["strata"][0]["counts"][0]["counts"]
                    .as_array_mut()
                    .expect("a list")
                    .pop();
            })),
            2,
            "strata[0].counts[0].counts: 24 counts, for a window of 25".to_owned(),
        ),
        (
            "reads",
            Some(changed(&|summary| {
                let reads = summary["strata"][0]["reads"].as_u64().expect("a number");
                summary["strata"][0]["reads"] = (reads + 1).into();
            })),
            2,
            "strata[0]: 61 reads, but 31 on the forward and 29 on the reverse strand".to_owned(),
        ),
        (
            "lengths",
            Some(changed(&|summary| {
                let count = summary["strata"][0]["lengths"]["+"][0][1]
                    .as_u64()
                    .expect("a count");
                summary["strata"][0]["lengths"]["+"][0][1] = (count + 1).into();
            })),
            2,
            "strata[0]: 31 reads on the forward strand, but lengths of 32".to_owned(),
        ),
        (
            "fewer-lengths",
            Some(changed(&|summary| {
                let lengths = summary["strata"][0]["lengths"]["+"]
                    .as_array_mut()
                    .expect("a list");
                let pair = lengths
                    .iter_mut()
                    .find(|pair| pair[1].as_u64() > Some(1))
                    .expect("a length of two reads");
                pair[1] = (pair[1].as_u64().expect("a count") - 1).into();
            })),
            2,
            "strata[0]: 31 reads on the forward strand, but lengths of 30".to_owned(),
        ),
        (
            "twice",
            Some(changed(&|summary| {
                let counts = summary["strata"][0]["counts"]
                    .as_array_mut()
                    .expect("a list");
                let first = counts[0].clone();
                counts.push(first);
            })),
            2,
            "a second entry of the same kind".to_owned(),
        ),
        (
            "treatment",
            Some(changed(&|summary| {
                summary["settings"]["treatment"] = "partial".into()
            })),
            2,
            "settings.treatment: \"partial\" is not a treatment".to_owned(),
        ),
        (
            "pairs",
            Some(changed(&|summary| {
                summary["settings"]["pairs"] = "mates".into()
            })),
            2,
            "settings.pairs: \"mates\" is not a way to count pairs".to_owned(),
        ),
        (
            "mates-as-reads",
            Some(changed(&|summary| {
                summary["settings"]["pairs"] = "reads".into();
                summary["reads"]["first_mates"] = 2.into();
            })),
            2,
            "reads: 2 reads of pairs counted as ends of fragments, but pairs counted as reads"
                .to_owned(),
        ),
        (
            "mates",
            Some(changed(&|summary| {
                summary["reads"]["first_mates"] = 30.into();
                summary["reads"]["last_mates"] = 31.into();
            })),
            2,
            "reads: 30 first and 31 last reads of pairs, but 60 used".to_owned(),
        ),
        (
            "masked-without-a-mask",
            Some(changed(&|summary| summary["reads"]["masked"] = 2.into())),
            2,
            "reads: 2 reads with masked bases, of 60 used, without a mask".to_owned(),
        ),
        (
            "masked",
            Some(changed(&|summary| {
                summary["settings"]["mask"] =
                    serde_json::json!({"file": "a.bed", "regions": 1, "positions": 5});
                summary["reads"]["masked"] = 61.into();
            })),
            2,
            "reads: 61 reads with masked bases, of 60 used".to_owned(),
        ),
        (
            "mask",
            Some(changed(&|summary| {
                summary["settings"]["mask"] = serde_json::json!({"file": 3});
            })),
            2,
            "settings.mask.file: not a string or null".to_owned(),
        ),
        (
            "context",
            Some(changed(&|summary| {
                summary["strata"][0]["counts"][a_entry]["context"] = "CpG".into();
            })),
            2,
            "context \"CpG\" does not go with reference A".to_owned(),
        ),
        (
            "used",
            Some(changed(&|summary| summary["reads"]["used"] = 59.into())),
            2,
            "strata[0]: 60 reads, but 59 used".to_owned(),
        ),
        (
            "identity-decimals",
            Some(changed(&|summary| {
                summary["strata"][0]["identity"][0][0] = 94.75.into();
            })),
            2,
            "strata[0].identity[0]: 94.75 is not a percent with at most one decimal".to_owned(),
        ),
        (
            "identity-above-all",
            Some(changed(&|summary| {
                summary["strata"][0]["identity"][0][0] = 100.5.into();
            })),
            2,
            "strata[0].identity[0]: 100.5 is not a percent with at most one decimal".to_owned(),
        ),
        (
            "identities",
            Some(changed(&|summary| {
                summary["strata"][0]["identity"][0][1] = 100.into();
            })),
            2,
            "strata[0]: 60 reads, but identities of 159".to_owned(),
        ),
        (
            "symbol",
            Some(changed(&|summary| {
                summary["strata"][0]["counts"][0]["read"] = "X".into();
            })),
            2,
            "\"X\" is not one of A, C, G, T, N and -".to_owned(),
        ),
        (
            "key",
            Some(changed(&|summary| {
                summary["settings"]["by"] = serde_json::json!(["lane"]);
            })),
            2,
            "settings.by[0]: \"lane\" is not a key of --by".to_owned(),
        ),
        (
            "flag",
            Some(changed(&|summary| {
                summary["settings"]["required_flags"] = serde_json::json!(["merged"]);
            })),
            2,
            "settings.required_flags[0]: \"merged\" is not a flag".to_owned(),
        ),
        (
            "unmapped",
            Some(changed(&|summary| {
                summary["settings"]["excluded_flags"] = serde_json::json!(["duplicate"]);
            })),
            2,
            "settings.excluded_flags: without unmapped, which are always left out".to_owned(),
        ),
    ];
    for (name, content, code, message) in &cases {
        let file = format!("{name}.json");
        if let Some(content) = content {
            fs::write(directory.join(&file), content).expect("file written");
        }
        let out = format!("out-{name}");
        let output = run(&directory, &["report", "-i", &file, "-o", &out], None);
        assert_eq!(
            output.status.code(),
            Some(i32::from(*code)),
            "{name}: {}",
            stderr(&output)
        );
        assert!(
            stderr(&output).starts_with(&format!("error: {file}: ")) || *name == "missing",
            "{name}: {}",
            stderr(&output)
        );
        assert!(
            stderr(&output).contains(message),
            "{name}: {}",
            stderr(&output)
        );
        assert!(
            !directory.join(&out).exists(),
            "{name}: something was written"
        );
    }

    // Wrong uses of the options.
    for (args, message) in [
        (
            &["--plot-positions", "26"][..],
            "--plot-positions 26 is more than the 25 positions counted in basic/damageprofiler-rs.json",
        ),
        (
            &["--no-plots", "--no-report"],
            "--no-plots and --no-report leave nothing to write",
        ),
        (&["--ymax", "0"], "a frequency above 0 and at most 1"),
    ] {
        let mut report = vec![
            "report",
            "-i",
            "basic/damageprofiler-rs.json",
            "-o",
            "out-options",
        ];
        report.extend(args);
        let output = run(&directory, &report, None);
        assert_eq!(
            output.status.code(),
            Some(1),
            "{args:?}: {}",
            stderr(&output)
        );
        assert!(
            stderr(&output).contains(message),
            "{args:?}: {}",
            stderr(&output)
        );
        assert!(!directory.join("out-options").exists());
    }
}

#[test]
fn a_file_of_a_later_format_one_is_read() {
    let directory = work("later");
    let mut summary = summary_of_basic(&directory);
    summary["format_version"] = "1.9".into();
    summary["a_new_key"] = serde_json::json!({ "with": [1, 2] });
    summary["settings"]["a_new_setting"] = true.into();
    summary["strata"][0]["a_new_number"] = 3.into();
    fs::write(
        directory.join("later.json"),
        serde_json::to_string_pretty(&summary).expect("JSON"),
    )
    .expect("file written");
    let output = run(
        &directory,
        &["report", "-i", "later.json", "-o", "later"],
        None,
    );
    assert!(output.status.success(), "{}", stderr(&output));
    assert!(drawn(&directory.join("later")) == drawn(&directory.join("basic")));
}

/// A file of format 1.4 has no identities: the report leaves out their plot,
/// and the other plots are those of a later file.
#[test]
fn a_file_of_format_1_4_has_no_identities() {
    let directory = work("format-1-4");
    let mut summary = summary_of_basic(&directory);
    summary["format_version"] = "1.4".into();
    for entry in summary["strata"].as_array_mut().expect("a list") {
        let entry = entry.as_object_mut().expect("an entry");
        for key in ["edit_distance_stats", "identity", "identity_stats"] {
            entry.remove(key).expect("a key of format 1.5");
        }
    }
    fs::write(
        directory.join("earlier.json"),
        serde_json::to_string_pretty(&summary).expect("JSON"),
    )
    .expect("file written");
    let output = run(
        &directory,
        &["report", "-i", "earlier.json", "-o", "earlier"],
        None,
    );
    assert!(output.status.success(), "{}", stderr(&output));
    assert_eq!(stderr(&output), "4 files written to earlier\n");
    assert!(!directory.join("earlier/plots/identity.svg").exists());
    let earlier = drawn(&directory.join("earlier"));
    let later = drawn(&directory.join("basic"));
    assert!(earlier[..3] == later[..3]);
    let page = String::from_utf8_lossy(&earlier[3].1).into_owned();
    assert!(!page.contains("identities-"), "an identity plot");
    assert!(!page.contains("mean identity"), "a mean identity");
}

/// A file of format 1.6 has no mask: its report is that of a later file
/// without one.
#[test]
fn a_file_of_format_1_6_has_no_mask() {
    let directory = work("format-1-6");
    let mut summary = summary_of_basic(&directory);
    summary["format_version"] = "1.6".into();
    summary["settings"]
        .as_object_mut()
        .expect("settings")
        .remove("mask")
        .expect("a key of format 1.7");
    summary["reads"]
        .as_object_mut()
        .expect("reads")
        .remove("masked")
        .expect("a key of format 1.7");
    fs::write(
        directory.join("earlier.json"),
        serde_json::to_string_pretty(&summary).expect("JSON"),
    )
    .expect("file written");
    let output = run(
        &directory,
        &["report", "-i", "earlier.json", "-o", "earlier"],
        None,
    );
    assert!(output.status.success(), "{}", stderr(&output));
    assert!(drawn(&directory.join("earlier")) == drawn(&directory.join("basic")));
}

/// A file of format 1.7 has no pattern: the report finds it in the counts,
/// as in a later file.
#[test]
fn a_file_of_format_1_7_has_no_pattern() {
    let directory = work("format-1-7");
    let mut summary = summary_of_basic(&directory);
    summary["format_version"] = "1.7".into();
    for entry in summary["strata"].as_array_mut().expect("a list") {
        entry
            .as_object_mut()
            .expect("an entry")
            .remove("pattern")
            .expect("a key of format 1.8");
    }
    fs::write(
        directory.join("earlier.json"),
        serde_json::to_string_pretty(&summary).expect("JSON"),
    )
    .expect("file written");
    let output = run(
        &directory,
        &["report", "-i", "earlier.json", "-o", "earlier"],
        None,
    );
    assert!(output.status.success(), "{}", stderr(&output));
    assert!(drawn(&directory.join("earlier")) == drawn(&directory.join("basic")));
}

/// A file older than format 1.6 does not say how the reads of pairs were
/// counted: each was a molecule of its own, and the report says so.
#[test]
fn a_file_of_format_1_5_counted_each_read_of_a_pair_as_a_molecule() {
    let directory = work("format-1-5");
    let mut summary = summary_of_basic(&directory);
    summary["format_version"] = "1.5".into();
    summary["settings"]
        .as_object_mut()
        .expect("settings")
        .remove("pairs")
        .expect("a key of format 1.6");
    let reads = summary["reads"].as_object_mut().expect("reads");
    for key in ["first_mates", "last_mates"] {
        reads.remove(key).expect("a key of format 1.6");
    }
    fs::write(
        directory.join("earlier.json"),
        serde_json::to_string_pretty(&summary).expect("JSON"),
    )
    .expect("file written");
    let output = run(
        &directory,
        &["report", "-i", "earlier.json", "-o", "earlier"],
        None,
    );
    assert!(output.status.success(), "{}", stderr(&output));
    let earlier = drawn(&directory.join("earlier"));
    let later = drawn(&directory.join("basic"));
    assert!(earlier[..4] == later[..4]);
    let page = String::from_utf8_lossy(&earlier[4].1).into_owned();
    let line = "<tr><th scope=\"row\">Reads of pairs</th><td>each counted as a molecule of its \
                own, with both ends and its own length</td></tr>\n";
    assert!(page.contains(line), "no line of the pairs");
    assert_eq!(
        page.replacen(line, "", 1),
        String::from_utf8_lossy(&later[4].1)
    );
}

/// A file of format 1.0, which has neither the settings of the filters nor
/// their reasons, is that of a run with the filters of `profile` unless told
/// otherwise.
#[test]
fn a_file_of_format_1_0_is_read() {
    let directory = work("format-1-0");
    let mut summary = summary_of_basic(&directory);
    summary["format_version"] = "1.0".into();
    let settings = summary["settings"].as_object_mut().expect("settings");
    for key in [
        "required_flags",
        "min_mapping_quality",
        "only_merged",
        "min_length",
        "max_length",
        "min_base_quality",
    ] {
        settings.remove(key).expect("a key of format 1.1");
    }
    let filtered = summary["reads"]["filtered"]
        .as_object_mut()
        .expect("reads left out");
    filtered.retain(|key, _| {
        [
            "unmapped",
            "secondary",
            "supplementary",
            "qc_fail",
            "duplicate",
        ]
        .contains(&key.as_str())
    });
    assert_eq!(filtered.len(), 5);
    fs::write(
        directory.join("earlier.json"),
        serde_json::to_string_pretty(&summary).expect("JSON"),
    )
    .expect("file written");
    let output = run(
        &directory,
        &["report", "-i", "earlier.json", "-o", "earlier"],
        None,
    );
    assert!(output.status.success(), "{}", stderr(&output));
    assert!(drawn(&directory.join("earlier")) == drawn(&directory.join("basic")));
}

#[test]
fn a_file_of_another_version_is_drawn_and_the_report_says_so() {
    let directory = work("version");
    let mut summary = summary_of_basic(&directory);
    let version = summary["tool_version"]
        .as_str()
        .expect("a version")
        .to_owned();
    summary["tool_version"] = "0.0.1-earlier".into();
    fs::write(
        directory.join("earlier.json"),
        serde_json::to_string(&summary).expect("JSON"),
    )
    .expect("file written");
    let output = run(
        &directory,
        &["report", "-i", "earlier.json", "-o", "earlier"],
        None,
    );
    assert!(output.status.success(), "{}", stderr(&output));
    assert_eq!(
        stderr(&output),
        "5 files written to earlier\n  the summary file was written by damageprofiler-rs \
         0.0.1-earlier; the report says so\n"
    );
    let before = drawn(&directory.join("basic"));
    let after = drawn(&directory.join("earlier"));
    // The plots hold no version.
    assert!(before[..4] == after[..4]);
    let page = String::from_utf8(after[4].1.clone()).expect("text");
    assert!(page.contains(&format!(
        "Counted by damageprofiler-rs 0.0.1-earlier with <code>profile</code>, drawn by \
         damageprofiler-rs {version} with <code>report</code>."
    )));
    assert!(page.contains(&format!(
        "<meta name=\"generator\" content=\"damageprofiler-rs {version}\"/>"
    )));
    assert!(page.contains("<p class=\"tool\">damageprofiler-rs 0.0.1-earlier</p>"));
    // Apart from the versions, the page is the one of the run.
    let original = String::from_utf8(before[4].1.clone()).expect("text");
    let lines = |page: &str| -> Vec<String> {
        page.lines()
            .filter(|line| !line.contains("damageprofiler-rs 0") && !line.contains(&version))
            .map(str::to_owned)
            .collect()
    };
    assert_eq!(lines(&page), lines(&original));
}
