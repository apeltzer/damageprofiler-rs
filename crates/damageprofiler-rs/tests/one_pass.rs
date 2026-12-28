//! `profile` with `--score-output` and `--score-table`: one pass has to give
//! what `profile` and `score` give when each is run by itself.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use assert_cmd::Command;

fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures")
        .canonicalize()
        .expect("the fixtures")
}

fn fixture(name: &str) -> String {
    fixtures().join(name).to_string_lossy().into_owned()
}

/// A new, empty folder.
fn scratch(name: &str) -> PathBuf {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("one_pass")
        .join(name);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("an old folder");
    }
    fs::create_dir_all(&directory).expect("a folder");
    directory
}

struct Ran {
    code: i32,
    stdout: Vec<u8>,
    stderr: String,
}

fn run_in(folder: &Path, arguments: &[&str]) -> Ran {
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .current_dir(folder)
        .args(arguments)
        .output()
        .expect("the command runs");
    Ran {
        code: output.status.code().expect("an exit code"),
        stdout: output.stdout,
        stderr: String::from_utf8_lossy(&output.stderr).into_owned(),
    }
}

/// Every file below a folder with its bytes.
fn files(folder: &Path) -> BTreeMap<PathBuf, Vec<u8>> {
    let mut found = BTreeMap::new();
    let mut pending = vec![folder.to_path_buf()];
    while let Some(next) = pending.pop() {
        for entry in fs::read_dir(&next).into_iter().flatten() {
            let path = entry.expect("an entry").path();
            if path.is_dir() {
                pending.push(path);
            } else {
                let name = path.strip_prefix(folder).expect("inside").to_path_buf();
                found.insert(name, fs::read(&path).expect("a file"));
            }
        }
    }
    found
}

/// SAM text without the lines that hold the command lines.
fn without_programs(sam: &[u8]) -> Vec<String> {
    String::from_utf8_lossy(sam)
        .lines()
        .filter(|line| !line.starts_with("@PG\tID:damageprofiler-rs"))
        .map(str::to_owned)
        .collect()
}

/// Runs both commands and the one pass, and compares all they write. `shared`
/// goes to both, `profile` to `profile` and `score` to `score`, there with the
/// names that `profile` has for them. Gives whether the runs succeeded.
fn compare(
    folder: &Path,
    input: &str,
    shared: &[&str],
    profile: &[&str],
    score: &[&str],
    threads: &str,
) -> bool {
    let what = format!("{input} {shared:?} {profile:?} {score:?} on {threads} threads");
    for old in ["apart", "table", "out"] {
        let _ = fs::remove_dir_all(folder.join(old));
    }
    let start = ["profile", "-i", input, "-o", "out", "--threads", threads];
    let alone = run_in(folder, &[&start, shared, profile].concat());
    fs::rename(folder.join("out"), folder.join("apart"))
        .or_else(|error| if alone.code == 0 { Err(error) } else { Ok(()) })
        .expect("the files of profile");
    let scored = run_in(
        folder,
        &[
            &["score", "-i", input, "-o", "apart.sam"],
            &["--table", "apart.tsv", "--threads", threads][..],
            shared,
            score,
        ]
        .concat(),
    );
    let prefixed: Vec<String> = score
        .iter()
        .map(|argument| argument.replace("--", "--score-"))
        .collect();
    let prefixed: Vec<&str> = prefixed.iter().map(String::as_str).collect();
    let both = run_in(
        folder,
        &[
            &start[..],
            &["--score-output", "together.sam"],
            &["--score-table", "together.tsv"],
            shared,
            profile,
            &prefixed,
        ]
        .concat(),
    );
    if alone.code != 0 || scored.code != 0 {
        assert_eq!(both.code, alone.code.max(scored.code), "{what}");
        let said = both.stderr.lines().last().expect("a message");
        assert!(
            [&alone, &scored]
                .iter()
                .any(|one| one.code != 0 && one.stderr.lines().last() == Some(said)),
            "{what}: {said}"
        );
        return false;
    }
    assert_eq!(both.code, 0, "{what}: {}", both.stderr);
    let (ours, theirs) = (files(&folder.join("out")), files(&folder.join("apart")));
    assert_eq!(
        ours.keys().collect::<Vec<_>>(),
        theirs.keys().collect::<Vec<_>>(),
        "{what}"
    );
    for (name, bytes) in &ours {
        assert!(*bytes == theirs[name], "{what}: {}", name.display());
    }
    let read = |name: &str| fs::read(folder.join(name)).expect(name);
    assert!(read("together.tsv") == read("apart.tsv"), "{what}: table");
    assert_eq!(
        without_programs(&read("together.sam")),
        without_programs(&read("apart.sam")),
        "{what}"
    );
    // The table alone, for which the reads are not needed whole.
    let table = run_in(
        folder,
        &[
            &["profile", "-i", input, "-o", "table", "--threads", threads],
            &["--score-table", "alone.tsv"][..],
            shared,
            profile,
        ]
        .concat(),
    );
    assert_eq!(table.code, 0, "{what}: {}", table.stderr);
    assert!(files(&folder.join("table")) == theirs, "{what}: table only");
    assert!(read("alone.tsv") == read("apart.tsv"), "{what}: table only");

    // What `profile` says, then what `score` says of the scores. What both
    // say before the pass is said once.
    let summary = scored.stderr.find(" records scored").map_or(0, |at| {
        scored.stderr[..at].rfind('\n').map_or(0, |line| line + 1)
    });
    let said = scored.stderr[summary..].replace("apart.sam", "together.sam");
    let index = |line: &&str| !line.starts_with("  only the parts of the input that its index");
    let expected: Vec<&str> = alone.stderr.lines().filter(index).collect();
    let expected = expected.join("\n") + "\n" + &said;
    assert_eq!(both.stderr, expected, "{what}");
    true
}

fn inputs(folder: &str, endings: &[&str]) -> Vec<String> {
    let mut found: Vec<String> = fs::read_dir(fixtures().join(folder))
        .expect("fixtures")
        .map(|entry| entry.expect("an entry").path())
        .filter(|path| {
            path.extension()
                .is_some_and(|ending| endings.iter().any(|one| ending == *one))
        })
        .map(|path| path.to_string_lossy().into_owned())
        .collect();
    found.sort();
    assert!(!found.is_empty(), "{folder}");
    found
}

/// Compares on every input with every reference, spread over some workers.
fn compare_all(name: &str, inputs: &[String], more: &[(&[&str], &[&str], &[&str])]) {
    let references: Vec<Option<String>> = [None]
        .into_iter()
        .chain(inputs_with_references().into_iter().map(Some))
        .collect();
    let runs: Vec<_> = inputs
        .iter()
        .flat_map(|input| references.iter().map(move |reference| (input, reference)))
        .collect();
    let workers = 4;
    let good: usize = std::thread::scope(|scope| {
        let started: Vec<_> = (0..workers)
            .map(|worker| {
                let runs = &runs;
                scope.spawn(move || {
                    let folder = scratch(&format!("{name}_{worker}"));
                    let mut good = 0;
                    for (number, (input, reference)) in
                        runs.iter().enumerate().skip(worker).step_by(workers)
                    {
                        let (shared, profile, score) = more[number / workers % more.len()];
                        let mut shared = shared.to_vec();
                        if let Some(reference) = reference {
                            shared.extend(["-r", reference]);
                        }
                        let threads = ["1", "2", "5"][number % 3];
                        good +=
                            usize::from(compare(&folder, input, &shared, profile, score, threads));
                    }
                    good
                })
            })
            .collect();
        started
            .into_iter()
            .map(|worker| worker.join().expect("a worker"))
            .sum()
    });
    assert!(good >= inputs.len() / 2, "only {good} runs succeed");
    assert!(good < runs.len(), "no run fails");
}

fn inputs_with_references() -> Vec<String> {
    ["chrT.fa", "ref1.fa", "gi.fa", "library.fa"]
        .iter()
        .map(|name| fixture(name))
        .collect()
}

const VARIANTS: [(&[&str], &[&str], &[&str]); 4] = [
    (&[], &[], &[]),
    (
        &["--library", "ss", "--min-baseq", "20"],
        &["--by", "reference,library", "--min-mapq", "30"],
        &["--threshold", "0"],
    ),
    (
        &["--treatment", "half"],
        &["--exclude-flags", "unmapped", "--subsample", "0.5"],
        &["--upper-threshold", "1.5", "--no-tag"],
    ),
    (
        &["--library", "ss", "--treatment", "full"],
        &[
            "--pairs",
            "reads",
            "--emit",
            "mapdamage-2.2.3,pmdtools-0.60",
        ],
        &["--threshold", "-1", "--upper-threshold", "2"],
    ),
];

#[test]
fn sam_and_bam_give_what_two_runs_give() {
    let mut all = inputs("", &["sam"]);
    all.extend(inputs("bam", &["bam"]));
    compare_all("sam", &all, &VARIANTS);
}

/// Here the reads that are written get their `MD` and `NM` tags on the way,
/// which must not change what is counted.
#[test]
fn cram_gives_what_two_runs_give() {
    compare_all("cram", &inputs("cram", &["cram"]), &VARIANTS);
}

#[test]
fn many_reads_on_many_threads_keep_their_order() {
    let folder = scratch("many");
    let text = fs::read_to_string(fixture("simulated.sam")).expect("the fixture");
    let (header, reads): (Vec<&str>, Vec<&str>) =
        text.lines().partition(|line| line.starts_with('@'));
    let mut many = header.join("\n") + "\n";
    for _ in 0..10 {
        many.push_str(&(reads.join("\n") + "\n"));
    }
    fs::write(folder.join("many.sam"), many).expect("written");
    for (threads, (shared, profile, score)) in ["1", "2", "4", "9"].iter().zip(VARIANTS) {
        assert!(compare(
            &folder, "many.sam", shared, profile, score, threads
        ));
    }
}

/// Reads outside the selection have scores too, although the index would let
/// the pass leave them out.
#[test]
fn every_read_is_scored_whatever_is_selected() {
    let folder = scratch("selected");
    let reference = fixture("chrT.fa");
    for input in ["reads.bam", "reads.cram", "reads.sam.gz"] {
        let input = fixture(&format!("regions/{input}"));
        for select in ["edges.bed", "scattered.bed"] {
            let regions = fixture(&format!("regions/{select}"));
            // The run by itself names the index that it used in its messages
            // only.
            let shared: &[&str] = &["-r", &reference];
            let fits = run_in(
                &folder,
                &[&["profile", "-i", &input, "-o", "fits"], shared].concat(),
            );
            let shared = if fits.code == 0 { shared } else { &[] };
            assert!(
                compare(&folder, &input, shared, &["--regions", &regions], &[], "2"),
                "{input}"
            );
            let table = fs::read_to_string(folder.join("together.tsv")).expect("the table");
            let summary = fs::read_to_string(folder.join("out/damageprofiler-rs.json"));
            let summary: serde_json::Value =
                serde_json::from_str(&summary.expect("the summary")).expect("JSON");
            let counted = summary["reads"]["used"].as_u64();
            assert!(
                counted.is_some_and(|counted| counted + 1 < table.lines().count() as u64),
                "{input}: {counted:?}"
            );
        }
    }
}

/// The mask is about the counts; the scores are those of the reference.
#[test]
fn the_mask_does_not_change_the_scores() {
    let folder = scratch("mask");
    let (reference, mask) = (fixture("library.fa"), fixture("mask/library_mask.bed"));
    assert!(compare(
        &folder,
        &fixture("library.sam"),
        &["-r", &reference],
        &["--mask-bed", &mask],
        &[],
        "1"
    ));
}

#[test]
fn either_file_can_be_asked_for_alone_and_go_to_standard_output() {
    let folder = scratch("alone");
    let input = fixture("simulated.sam");
    let score = run_in(&folder, &["score", "-i", &input, "--table", "-"]);
    let start = ["profile", "-i", &input, "-o", "new/out"];
    let table = run_in(&folder, &[&start[..], &["--score-table", "-"]].concat());
    assert_eq!((table.code, score.code), (0, 0), "{}", table.stderr);
    assert!(table.stdout == score.stdout && !table.stdout.is_empty());
    assert!(!table.stderr.contains("written to -"));

    let to = ["-o", "-", "--output-format", "sam"];
    let score = run_in(&folder, &[&["score", "-i", &input], &to[..]].concat());
    let to = ["--score-output", "-", "--score-output-format", "sam"];
    let reads = run_in(&folder, &[&start[..], &to].concat());
    assert_eq!(reads.code, 0, "{}", reads.stderr);
    assert_eq!(
        without_programs(&reads.stdout),
        without_programs(&score.stdout)
    );
    assert!(reads.stderr.contains("2000 written to -"));

    // BAM unless said otherwise, and a file in a folder that is made for it.
    let reads = run_in(&folder, &[&start[..], &["--score-output", "-"]].concat());
    assert!(reads.stdout.starts_with(&[0x1f, 0x8b]));
    fs::remove_dir_all(folder.join("new")).expect("removed");
    let inside = run_in(
        &folder,
        &[&start[..], &["--score-table", "new/out/scores.tsv"]].concat(),
    );
    assert_eq!(inside.code, 0, "{}", inside.stderr);
    assert!(fs::read(folder.join("new/out/scores.tsv")).expect("the table") == table.stdout);
}

#[test]
fn bam_and_cram_hold_the_same_reads_as_from_score() {
    let folder = scratch("formats");
    let (input, reference) = (fixture("simulated.sam"), fixture("simulated.fa"));
    for format in ["bam", "cram"] {
        let (one, other) = (format!("one.{format}"), format!("other.{format}"));
        let common = ["-i", &input, "-r", &reference, "--threads", "4"];
        let score = run_in(&folder, &[&["score", "-o", &one], &common[..]].concat());
        assert_eq!(score.code, 0, "{}", score.stderr);
        let profile = ["profile", "-o", "out", "--score-output", &other];
        let both = run_in(&folder, &[&profile, &common[..]].concat());
        assert_eq!(both.code, 0, "{}", both.stderr);
        let [one, other] = [&one, &other].map(|file| {
            let to = ["-o", "-", "--output-format", "sam", "--no-tag"];
            let text = run_in(
                &folder,
                &[&["score", "-i", file, "-r", &reference], &to[..]].concat(),
            );
            assert_eq!(text.code, 0, "{}", text.stderr);
            without_programs(&text.stdout)
        });
        assert!(one.len() > 2000);
        assert_eq!(one, other, "{format}");
    }
}

#[test]
fn what_does_not_fit_together_is_refused_before_anything_is_written() {
    let folder = scratch("refused");
    let input = fixture("simulated.sam");
    for (more, said) in [
        (
            &["--score-table", "s.tsv", "--max-reads", "5"][..],
            "--max-reads",
        ),
        (
            &["--score-output", "s.sam", "--max-reads", "5"],
            "--max-reads",
        ),
        (
            &["--score-table", "s.tsv", "--score-threshold", "1"],
            "--score-output",
        ),
        (
            &["--score-table", "s.tsv", "--score-upper-threshold", "1"],
            "--score-output",
        ),
        (
            &["--score-table", "s.tsv", "--score-no-tag"],
            "--score-output",
        ),
        (
            &["--score-table", "s.tsv", "--score-output-format", "sam"],
            "--score-output",
        ),
        (
            &["--score-output", "s.sam", "--score-threshold", "nan"],
            "not a number",
        ),
        (
            &[
                "--score-output",
                "s.sam",
                "--score-threshold",
                "2",
                "--score-upper-threshold",
                "2",
            ],
            "no score is at least 2 (--score-threshold) and below 2 (--score-upper-threshold)",
        ),
        (
            &["--score-output", "s.sam", "--score-table", "./s.sam"],
            "--score-output and --score-table are the same file",
        ),
        (
            &["--score-output", "s.txt"],
            "give the format with --score-output-format",
        ),
        (
            &["--score-output", "s.cram"],
            "writing CRAM needs --reference",
        ),
        (
            &["--score-table", "out/lengths.tsv"],
            "out/lengths.tsv (--score-table) is a file of the profile",
        ),
        (
            &["--score-table", "./out/report.html"],
            "is a file of the profile",
        ),
        (
            &["--score-table", "out/plots/damage.svg"],
            "is a file of the profile",
        ),
        (
            &["--score-table", "out/compat/pmdtools/first.txt"],
            "is a file of the profile",
        ),
        (
            &[
                "--score-table",
                "out/compat/mapdamage/results_simulated/dnacomp.txt",
            ],
            "is a file of the profile",
        ),
        (
            &[
                "--score-output",
                "out/counts.tsv",
                "--score-output-format",
                "sam",
            ],
            "out/counts.tsv (--score-output) is a file of the profile",
        ),
    ] {
        let start = ["profile", "-i", &input, "-o", "out"];
        let ran = run_in(&folder, &[&start, more].concat());
        assert_eq!(ran.code, 1, "{more:?}: {}", ran.stderr);
        assert!(ran.stderr.contains(said), "{more:?}: {}", ran.stderr);
        assert!(files(&folder).is_empty(), "{more:?}");
    }
}

/// Only the files of the profile itself are refused, also by another way to
/// the folder.
#[test]
fn files_beside_those_of_the_profile_are_fine() {
    let folder = scratch("beside");
    let input = fixture("basic.sam");
    let start = ["profile", "-i", &input, "-o", "out"];
    for table in ["lengths.tsv", "out/plots.tsv"] {
        let ran = run_in(&folder, &[&start[..], &["--score-table", table]].concat());
        assert_eq!(ran.code, 0, "{table}: {}", ran.stderr);
        assert!(folder.join(table).is_file());
    }
    #[cfg(unix)]
    {
        std::os::unix::fs::symlink("out", folder.join("link")).expect("a link");
        let before = files(&folder.join("out"));
        // One file that is there and one that is not.
        fs::remove_file(folder.join("out/report.html")).expect("removed");
        for table in ["link/lengths.tsv", "link/report.html"] {
            let ran = run_in(&folder, &[&start[..], &["--score-table", table]].concat());
            assert_eq!(ran.code, 1, "{table}: {}", ran.stderr);
        }
        assert_eq!(before.len(), files(&folder.join("out")).len() + 1);
    }
}

/// The input is never written over, and an error that `score` ends with ends
/// the pass, with nothing of the profile written.
#[test]
fn errors_of_the_scores_end_the_run() {
    let folder = scratch("errors");
    let copy = folder.join("in.sam");
    fs::copy(fixture("simulated.sam"), &copy).expect("copied");
    let before = fs::read(&copy).expect("the copy");
    let start = ["profile", "-i", "in.sam", "-o", "out"];
    let ran = run_in(
        &folder,
        &[&start[..], &["--score-output", "in.sam"]].concat(),
    );
    assert_eq!(ran.code, 2, "{}", ran.stderr);
    assert!(fs::read(&copy).expect("the copy") == before);

    let ran = run_in(
        &folder,
        &[&start[..], &["--score-table", "nowhere/scores.tsv"]].concat(),
    );
    assert_eq!(ran.code, 2, "{}", ran.stderr);
    assert!(ran.stderr.contains("nowhere/scores.tsv"), "{}", ran.stderr);

    // A duplicate without an MD tag is not counted, but it cannot be scored.
    let text = String::from_utf8(before).expect("text");
    let read = text.lines().last().expect("a read");
    let mut columns: Vec<&str> = read.split('\t').collect();
    columns[1] = "1024";
    columns.retain(|column| !column.starts_with("MD:"));
    fs::write(&copy, text.clone() + &columns.join("\t") + "\n").expect("written");
    assert_eq!(run_in(&folder, &start).code, 0);
    fs::remove_dir_all(folder.join("out")).expect("removed");
    for threads in ["1", "4"] {
        let more = ["--score-table", "s.tsv", "--threads", threads];
        let ran = run_in(&folder, &[&start[..], &more].concat());
        let alone = run_in(&folder, &["score", "-i", "in.sam", "--table", "t.tsv"]);
        assert_eq!((ran.code, alone.code), (2, 2));
        assert_eq!(ran.stderr, alone.stderr);
        assert!(files(&folder.join("out")).is_empty());
    }
}
