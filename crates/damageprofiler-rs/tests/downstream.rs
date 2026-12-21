//! Programs that read the tables of `profile --emit mapdamage-2.2.3` make of
//! them what they make of mapDamage's.
//!
//! gargammel 1.3.1 reads `misincorporation.txt`: `mapDamage2prof` turns it
//! into the profiles of its simulator, and `deamSim -mapdamage` puts damage
//! at its rates on fragments. The golden cases `mapdamage2prof/*` and
//! `deamsim/*` recorded both on mapDamage 2.2.3's table of a recorded case
//! (`*-mapdamage`) and on the table that `profile` writes for the same inputs
//! (`*-ours`), committed in `tests/fixtures/downstream/`. What gargammel wrote
//! has to be the same for both, and the committed tables have to be what
//! `profile` writes today. That includes how it ends: gargammel takes the
//! fourth line of a table for its column names, and stops on the tables of
//! mapDamage's `-Q` and of `--min-baseq`, whose fourth line is a comment.
//!
//! MultiQC's mapDamage module is compared on real data by
//! `cargo xtask differential` (`docs/decisions/0017-mapdamage-tables.md`).

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use assert_cmd::Command;
use serde_json::Value;
use sha2::{Digest, Sha256};

fn repository() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

/// The recorded mapDamage cases whose table gargammel reads, with the inputs
/// of mapDamage and the options of `profile` for its other options.
const TABLES: [(&str, &str, &str, &[&str]); 3] = [
    ("library", "library.sam", "library.fa", &[]),
    ("two-refs", "two_refs.sam", "two_refs.fa", &[]),
    (
        "qualities-q20",
        "qualities_scored.sam",
        "ref1.fa",
        &["--min-baseq", "20"],
    ),
];

/// The first line of a table without the version of this tool, which the
/// committed tables keep from when they were written.
fn without_version(table: &str) -> String {
    let (first, rest) = table.split_once('\n').expect("more than one line");
    let first = match first.split_once("damageprofiler-rs ") {
        Some((before, after)) => {
            let (_, layout) = after.split_once(' ').expect("a version, then the layout");
            format!("{before}damageprofiler-rs VERSION {layout}")
        }
        None => first.to_owned(),
    };
    format!("{first}\n{rest}")
}

#[test]
fn the_committed_tables_are_what_profile_writes() {
    let fixtures = repository().join("tests/fixtures");
    for (case, sam, fasta, more) in TABLES {
        // As mapDamage was run: in a folder with the inputs under these names.
        let work = Path::new(env!("CARGO_TARGET_TMPDIR"))
            .join("downstream")
            .join(case);
        if work.exists() {
            fs::remove_dir_all(&work).expect("old working directory removed");
        }
        fs::create_dir_all(&work).expect("working directory");
        for input in [sam, fasta] {
            fs::copy(fixtures.join(input), work.join(input)).expect("input copied");
        }
        Command::cargo_bin("damageprofiler-rs")
            .expect("binary built")
            .args([
                "profile",
                "--emit",
                "mapdamage-2.2.3",
                "-i",
                sam,
                "-r",
                fasta,
            ])
            .args(more)
            .args(["-o", "out", "--no-plots", "--no-report"])
            .current_dir(&work)
            .assert()
            .success();
        let stem = sam.strip_suffix(".sam").expect("a SAM file");
        let written = fs::read_to_string(
            work.join("out/compat/mapdamage")
                .join(format!("results_{stem}"))
                .join("misincorporation.txt"),
        )
        .expect("the table written");
        assert!(written.starts_with(&format!(
            "# table produced by damageprofiler-rs {} in the layout of mapDamage version 2.2.3\n",
            env!("CARGO_PKG_VERSION")
        )));
        let committed = fs::read_to_string(
            fixtures
                .join("downstream")
                .join(case)
                .join("misincorporation.txt"),
        )
        .expect("the committed table");
        assert!(
            without_version(&written) == without_version(&committed),
            "{case}: profile writes another table than tests/fixtures/downstream/{case} holds; \
             run tests/fixtures/make_downstream.sh and record mapdamage2prof and deamsim again"
        );
    }
}

/// The files of a golden case's `expected` folder.
fn expected(case: &Path) -> BTreeMap<String, Vec<u8>> {
    let mut files = BTreeMap::new();
    for entry in fs::read_dir(case.join("expected")).expect("expected output") {
        let path = entry.expect("an entry").path();
        let name = path
            .file_name()
            .expect("a name")
            .to_string_lossy()
            .into_owned();
        files.insert(name, fs::read(&path).expect("a file"));
    }
    files
}

/// The SHA-256 of a case's input `misincorporation.txt` when it was
/// recorded, and the exit code of gargammel.
fn recorded(case: &Path) -> (String, Value) {
    let provenance: Value = serde_json::from_str(
        &fs::read_to_string(case.join("provenance.json")).expect("provenance"),
    )
    .expect("JSON");
    (
        provenance["inputs_sha256"]["misincorporation.txt"]
            .as_str()
            .expect("the table as input")
            .to_owned(),
        provenance["exit_code"].clone(),
    )
}

fn sha256(path: &Path) -> String {
    Sha256::digest(fs::read(path).expect("a file"))
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

#[test]
fn gargammel_makes_of_our_tables_what_it_makes_of_mapdamages() {
    let golden = repository().join("tests/golden");
    let mut pairs = 0;
    for tool in ["mapdamage2prof", "deamsim"] {
        let mut cases: Vec<String> = fs::read_dir(golden.join(tool))
            .expect("the recordings")
            .map(|entry| {
                entry
                    .expect("an entry")
                    .file_name()
                    .to_string_lossy()
                    .into_owned()
            })
            .collect();
        cases.sort();
        for ours in cases.iter().filter(|name| name.ends_with("-ours")) {
            let theirs = format!("{}-mapdamage", ours.strip_suffix("-ours").expect("ours"));
            assert!(cases.contains(&theirs), "{tool}/{ours} has no {theirs}");
            // `<table>-<mode>-ours`, where the table is a mapDamage case.
            let table = ours.rsplitn(3, '-').nth(2).expect("a table");
            let (ours_dir, theirs_dir) = (
                golden.join(tool).join(ours),
                golden.join(tool).join(&theirs),
            );
            // Recorded on the tables as they are committed.
            let (ours_table, ours_exit) = recorded(&ours_dir);
            let (theirs_table, theirs_exit) = recorded(&theirs_dir);
            assert_eq!(
                ours_table,
                sha256(
                    &repository()
                        .join("tests/fixtures/downstream")
                        .join(table)
                        .join("misincorporation.txt")
                ),
                "{tool}/{ours}"
            );
            assert_eq!(
                theirs_table,
                sha256(
                    &golden
                        .join("mapdamage")
                        .join(table)
                        .join("expected/misincorporation.txt")
                ),
                "{tool}/{theirs}"
            );
            assert_eq!(ours_exit, theirs_exit, "{tool}: {ours} and {theirs}");
            let (from_ours, from_theirs) = (expected(&ours_dir), expected(&theirs_dir));
            assert!(!from_ours.is_empty(), "{tool}/{ours} wrote nothing");
            assert!(
                from_ours == from_theirs,
                "{tool}: {ours} and {theirs} differ"
            );
            pairs += 1;
        }
        assert!(
            cases.iter().all(|name| name.ends_with("-ours")
                || cases.contains(&format!(
                    "{}-ours",
                    name.strip_suffix("-mapdamage").unwrap_or(name)
                ))),
            "{tool}: a case without its pair"
        );
    }
    assert_eq!(pairs, 9);
}
