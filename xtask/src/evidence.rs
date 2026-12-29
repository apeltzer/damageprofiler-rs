//! The pages about reliability agree with the records they speak of:
//! `docs/validation.md`, `docs/deviations.md` and `docs/upstream-versions.md`.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};

use crate::golden;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("..")
}

fn text(path: &str) -> String {
    fs::read_to_string(root().join(path)).unwrap_or_else(|err| panic!("{path}: {err}"))
}

/// The cells of the rows of all tables whose first cell begins with `start`.
fn rows(page: &str, start: &str) -> Vec<Vec<String>> {
    page.lines()
        .filter(|line| line.starts_with(&format!("| {start}")))
        .map(|line| {
            line.trim_matches('|')
                .split(" | ")
                .map(|cell| cell.trim().to_owned())
                .collect()
        })
        .collect()
}

/// The deviations named in a text, such as `D-07`.
fn identifiers(text: &str) -> BTreeSet<String> {
    text.match_indices("D-")
        .filter(|&(at, _)| !text[..at].ends_with(|c: char| c.is_ascii_alphanumeric()))
        .filter_map(|(at, _)| {
            let digits: String = text[at + 2..]
                .chars()
                .take_while(char::is_ascii_digit)
                .collect();
            (digits.len() == 2).then(|| format!("D-{digits}"))
        })
        .collect()
}

/// The deviations that have a row in the register, in the order of the page.
fn registered() -> Vec<String> {
    rows(&text("docs/deviations.md"), "D-")
        .into_iter()
        .map(|cells| cells[0].clone())
        .collect()
}

#[test]
fn every_deviation_has_one_row_and_no_number_is_left_out() {
    let mut found = registered();
    found.sort();
    let expected: Vec<String> = (1..=found.len())
        .map(|number| format!("D-{number:02}"))
        .collect();
    assert_eq!(found, expected);
}

#[test]
fn every_deviation_says_what_shows_it() {
    let page = text("docs/deviations.md");
    for cells in rows(&page, "D-") {
        let shown = cells.last().expect("a cell");
        assert!(shown.len() > 3 && shown != "none yet", "{}", cells[0]);
    }
}

#[test]
fn the_pages_and_records_name_only_registered_deviations() {
    let registered: BTreeSet<String> = registered().into_iter().collect();
    let mut pages = vec![
        "README.md".to_owned(),
        "CHANGELOG.md".to_owned(),
        "tests/differential/record.md".to_owned(),
        "tests/differential/runs.toml".to_owned(),
    ];
    for folder in ["docs", "docs/decisions", "docs/migration", "docs/tutorials"] {
        for entry in fs::read_dir(root().join(folder)).expect("a folder") {
            let name = entry
                .expect("an entry")
                .file_name()
                .into_string()
                .expect("a name");
            if Path::new(&name).extension().is_some_and(|end| end == "md") {
                pages.push(format!("{folder}/{name}"));
            }
        }
    }
    for page in pages {
        let unknown: Vec<String> = identifiers(&text(&page))
            .difference(&registered)
            .cloned()
            .collect();
        assert!(unknown.is_empty(), "{page}: {unknown:?}");
    }
}

/// The recorded cases of each tool: folders with a `case.toml`.
fn cases() -> BTreeMap<String, usize> {
    let mut found = BTreeMap::new();
    for tool in fs::read_dir(root().join("tests/golden")).expect("a folder") {
        let tool = tool.expect("an entry");
        if !tool.path().is_dir() {
            continue;
        }
        let count = fs::read_dir(tool.path())
            .expect("a folder")
            .filter(|case| {
                case.as_ref()
                    .expect("an entry")
                    .path()
                    .join("case.toml")
                    .exists()
            })
            .count();
        found.insert(tool.file_name().into_string().expect("a name"), count);
    }
    found
}

#[test]
fn the_report_has_the_pinned_tools_and_their_recorded_cases() {
    let manifest = golden::manifest(&root()).expect("the manifest");
    let page = text("docs/validation.md");
    let start = page.find("\n## Original tools\n").expect("the section");
    let end = page[start + 1..].find("\n## ").expect("a next one") + start + 1;
    let found: BTreeSet<Vec<String>> = rows(&page[start..end], "`")
        .into_iter()
        .map(|mut cells| {
            cells.remove(1);
            cells
        })
        .collect();
    let cases = cases();
    let expected: BTreeSet<Vec<String>> = manifest
        .tools
        .iter()
        .map(|(name, tool)| {
            vec![
                format!("`{name}`"),
                tool.version.clone(),
                format!("`{}`", tool.tag),
                cases.get(name).copied().unwrap_or(0).to_string(),
            ]
        })
        .collect();
    assert_eq!(found, expected);
}

#[test]
fn the_report_has_the_numbers_and_the_date_of_the_record_on_real_data() {
    let record = text("tests/differential/record.md");
    let page = text("docs/validation.md");
    // "- 64 runs, 357 files of the original tools compared, **345 identical**: 25 runs
    // against DamageProfiler 1.1 with 290 files, …"
    let result = record
        .lines()
        .find(|line| line.contains(" identical**: "))
        .expect("the result");
    let numbers: Vec<&str> = result
        .split(|c: char| !c.is_ascii_digit())
        .filter(|part| !part.is_empty())
        .collect();
    let (runs, files, identical) = (numbers[0], numbers[1], numbers[2]);
    let date = record
        .split("--record` on ")
        .nth(1)
        .and_then(|rest| rest.get(..10))
        .expect("the date");
    let stated = format!(
        "of {date}: {runs} runs of five original tools, with {identical} of {files} files identical."
    );
    assert!(page.contains(&stated), "not in the report: {stated}");
    let legacy = result
        .split(" files, ")
        .find_map(|part| part.split("DamageProfiler 1.1 with ").nth(1))
        .expect("the files of DamageProfiler");
    for page in ["docs/validation.md", "README.md"] {
        let stated = format!("in {legacy} of {legacy} files on real data");
        assert!(text(page).contains(&stated), "not in {page}: {stated}");
    }
}

#[test]
fn the_policy_has_every_mode_with_the_pinned_version() {
    let manifest = golden::manifest(&root()).expect("the manifest");
    let page = text("docs/upstream-versions.md");
    for (label, tool, mode) in [
        ("DamageProfiler", "damageprofiler", "dp"),
        ("mapDamage2", "mapdamage", "mapdamage"),
        ("PMDtools", "pmdtools", "pmdtools"),
        ("bamUtil", "bamutil", "bamutil"),
    ] {
        let version = &manifest.tools[tool].version;
        let row = &rows(&page, label)[0];
        assert!(row[1].starts_with(version.as_str()), "{label}: {}", row[1]);
        for span in row[2].split('`').skip(1).step_by(2) {
            assert!(span.ends_with(&format!("{mode}-{version}")), "{span}");
        }
    }
    // The modes that the commands take, as the generated reference lists them.
    let mut modes = BTreeSet::new();
    for entry in fs::read_dir(root().join("docs/commands")).expect("a folder") {
        let page = fs::read_to_string(entry.expect("an entry").path()).expect("a page");
        for span in page.split('`').skip(1).step_by(2) {
            let known = ["mapdamage-", "pmdtools-", "bamutil-", "dp-"]
                .iter()
                .any(|start| span.starts_with(start));
            if known {
                modes.insert(span.to_owned());
            }
        }
    }
    assert!(modes.len() >= 3, "{modes:?}");
    for mode in modes {
        assert!(page.contains(&mode), "{mode} is not in the policy");
    }
}
