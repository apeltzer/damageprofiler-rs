//! `cargo xtask release`: what the workflow `release.yml` needs for a release.
//!
//! `check` compares the version in every place that has it, and with a tag also
//! the changelog and the pages that say there is no release. `notes` prints the
//! section of the changelog. `archive` packs a built program with its licences
//! (docs/decisions/0051-release-automation.md).

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use anyhow::{Context, Result, bail, ensure};
use serde_json::Value;

use crate::golden;

const PROGRAM: &str = "damageprofiler-rs";
/// The packages that go to crates.io, which have the version of the workspace.
const PACKAGES: [&str; 2] = ["damageprofiler-core", "damageprofiler-rs"];
/// Manifests that name `damageprofiler-core` with a version.
const DEPENDENTS: [&str; 2] = ["crates/damageprofiler-rs/Cargo.toml", "benches/Cargo.toml"];
/// Pages that say so as long as there is no release, and what they say.
const NO_RELEASE: [(&str, &str); 3] = [
    ("README.md", "no release"),
    ("docs/index.md", "There is no release yet"),
    ("docs/installing.md", "There is no release yet"),
];
/// GitHub takes no longer text for a release.
const LONGEST_NOTES: usize = 125_000;

const MIT: &str = r#"Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.
"#;

fn toml(root: &Path, file: &str) -> Result<toml::Table> {
    let text = fs::read_to_string(root.join(file)).with_context(|| format!("reading {file}"))?;
    text.parse().with_context(|| format!("parsing {file}"))
}

/// The text at a place in a manifest.
fn at<'a>(manifest: &'a toml::Table, keys: &[&str]) -> Option<&'a str> {
    let (last, tables) = keys.split_last()?;
    let mut table = manifest;
    for key in tables {
        table = table.get(*key)?.as_table()?;
    }
    table.get(*last)?.as_str()
}

/// The version of the workspace, which has to be that of everything released.
fn version(root: &Path) -> Result<String> {
    let manifest = toml(root, "Cargo.toml")?;
    let version = at(&manifest, &["workspace", "package", "version"])
        .context("Cargo.toml: no version of the workspace")?;
    for file in DEPENDENTS {
        let manifest = toml(root, file)?;
        let named = ["dependencies", "dev-dependencies"]
            .iter()
            .find_map(|kind| at(&manifest, &[kind, "damageprofiler-core", "version"]))
            .with_context(|| format!("{file}: no version of damageprofiler-core"))?;
        ensure!(
            named == version,
            "{file} asks for damageprofiler-core {named}, and Cargo.toml has {version}"
        );
    }
    let lock = toml(root, "Cargo.lock")?;
    let packages = lock.get("package").and_then(toml::Value::as_array);
    for name in PACKAGES {
        let locked = packages
            .into_iter()
            .flatten()
            .filter_map(toml::Value::as_table)
            .find(|p| at(p, &["name"]) == Some(name))
            .and_then(|p| at(p, &["version"]))
            .with_context(|| format!("Cargo.lock: no {name}"))?;
        ensure!(
            locked == version,
            "Cargo.lock has {name} {locked}, and Cargo.toml has {version}: run cargo check"
        );
    }
    Ok(version.to_owned())
}

/// Whether this is a date such as 2027-01-31.
fn is_date(text: &str) -> bool {
    text.len() == 10
        && text.bytes().enumerate().all(|(i, b)| match i {
            4 | 7 => b == b'-',
            _ => b.is_ascii_digit(),
        })
}

/// The part of the changelog under `## VERSION - DATE`, without that line.
fn section(changelog: &str, version: &str) -> Result<String> {
    let mut parts = changelog.split("\n## ").skip(1);
    let (date, body) = parts
        .find_map(|part| {
            let (heading, body) = part.split_once('\n').unwrap_or((part, ""));
            let date = heading.strip_prefix(version)?.strip_prefix(" - ")?;
            Some((date.trim(), body.trim()))
        })
        .with_context(|| format!("CHANGELOG.md has no heading \"## {version} - DATE\""))?;
    ensure!(
        is_date(date),
        "CHANGELOG.md: {date:?} after {version} is not a date such as 2027-01-31"
    );
    ensure!(
        !body.is_empty(),
        "CHANGELOG.md says nothing about {version}"
    );
    ensure!(
        body.len() <= LONGEST_NOTES,
        "CHANGELOG.md: the section of {version} has {} bytes, and GitHub takes {LONGEST_NOTES}",
        body.len()
    );
    Ok(body.to_owned())
}

/// What is wrong with releasing `version` under `tag`; nothing if it is ready.
fn obstacles(root: &Path, version: &str, tag: &str) -> Result<Vec<String>> {
    let mut found = Vec::new();
    if tag != format!("v{version}") {
        found.push(format!(
            "the tag is {tag}, and the version of Cargo.toml is {version}"
        ));
    }
    if version == "0.0.0" {
        found.push("0.0.0 is the version of a program without a release".to_owned());
    }
    let read =
        |file: &str| fs::read_to_string(root.join(file)).with_context(|| format!("reading {file}"));
    if let Err(error) = section(&read("CHANGELOG.md")?, version) {
        found.push(format!("{error:#}"));
    }
    for (file, words) in NO_RELEASE {
        if read(file)?.contains(words) {
            found.push(format!("{file} still says {words:?}"));
        }
    }
    Ok(found)
}

/// Compares the versions, and with a tag looks for what a release lacks.
pub fn check(tag: Option<&str>) -> Result<()> {
    let root = golden::repo_root()?;
    let version = version(&root)?;
    if let Some(tag) = tag {
        let found = obstacles(&root, &version, tag)?;
        ensure!(found.is_empty(), "not ready:\n  {}", found.join("\n  "));
        println!("{version} is ready to be released as {tag}");
    } else {
        println!("every place has version {version}");
    }
    Ok(())
}

/// Prints what the changelog says about the version of the workspace.
pub fn notes() -> Result<()> {
    let root = golden::repo_root()?;
    let changelog = fs::read_to_string(root.join("CHANGELOG.md"))?;
    println!("{}", section(&changelog, &version(&root)?)?);
    Ok(())
}

/// Runs a program and gives what it printed.
fn output(command: &mut Command) -> Result<String> {
    let output = command
        .stdin(Stdio::null())
        .stderr(Stdio::inherit())
        .output()
        .with_context(|| format!("starting {command:?}"))?;
    ensure!(output.status.success(), "{command:?} failed");
    String::from_utf8(output.stdout).with_context(|| format!("output of {command:?}"))
}

fn text<'a>(value: &'a Value, key: &str) -> &'a str {
    value[key].as_str().unwrap_or_default()
}

/// The packages of other people that the program for `target` is built from.
fn libraries(metadata: &Value) -> Result<Vec<&Value>> {
    let list = |value: &'_ Value| value.as_array().cloned().unwrap_or_default();
    let packages: BTreeMap<&str, &Value> = metadata["packages"]
        .as_array()
        .context("cargo metadata: no packages")?
        .iter()
        .map(|p| (text(p, "id"), p))
        .collect();
    let needs: BTreeMap<String, Vec<String>> = list(&metadata["resolve"]["nodes"])
        .iter()
        .map(|node| {
            let normal = list(&node["deps"])
                .iter()
                // Not those for tests and build scripts, whose kind has a name.
                .filter(|d| list(&d["dep_kinds"]).iter().any(|k| k["kind"].is_null()))
                .map(|d| text(d, "pkg").to_owned())
                .collect();
            (text(node, "id").to_owned(), normal)
        })
        .collect();
    let mut open: Vec<String> = packages
        .values()
        .filter(|p| text(p, "name") == PROGRAM)
        .map(|p| text(p, "id").to_owned())
        .collect();
    ensure!(!open.is_empty(), "cargo metadata: no {PROGRAM}");
    let mut seen = BTreeSet::new();
    while let Some(id) = open.pop() {
        if seen.insert(id.clone()) {
            open.extend(needs.get(&id).into_iter().flatten().cloned());
        }
    }
    let mut found: Vec<&Value> = seen
        .iter()
        .filter_map(|id| packages.get(id.as_str()).copied())
        // Without a source: a package of this repository.
        .filter(|p| !p["source"].is_null())
        .collect();
    found.sort_by_key(|p| (text(p, "name"), text(p, "version")));
    Ok(found)
}

fn is_licence(name: &str) -> bool {
    let name = name.to_uppercase();
    [
        "LICENSE",
        "LICENCE",
        "COPYING",
        "COPYRIGHT",
        "NOTICE",
        "UNLICENSE",
    ]
    .iter()
    .any(|start| name.starts_with(start))
}

/// The licence files in a folder and those below it, in the order of their names.
fn licence_files(folder: &Path, found: &mut Vec<PathBuf>) -> Result<()> {
    let mut entries = fs::read_dir(folder)
        .with_context(|| format!("reading {}", folder.display()))?
        .collect::<Result<Vec<_>, _>>()?;
    entries.sort_by_key(fs::DirEntry::file_name);
    for entry in entries {
        let kind = entry.file_type()?;
        if kind.is_dir() {
            licence_files(&entry.path(), found)?;
        } else if kind.is_file() && is_licence(&entry.file_name().to_string_lossy()) {
            found.push(entry.path());
        }
    }
    Ok(())
}

/// The licences of all libraries in the program, each text once.
fn third_party(metadata: &Value, target: &str) -> Result<String> {
    let mut page = format!(
        "{PROGRAM} is free software under the GNU General Public License, version 3 or\n\
         later (LICENSE). The program for {target}\n\
         contains the libraries below. The licences of the standard library of Rust are\n\
         in LICENSES-RUST.html.\n\n"
    );
    // The names of the packages that have a text, in the order of first use.
    let mut texts: Vec<(String, Vec<String>)> = Vec::new();
    let mut add = |text: String, name: &str| match texts.iter_mut().find(|(t, _)| *t == text) {
        Some((_, names)) if names.last().is_some_and(|last| last == name) => {}
        Some((_, names)) => names.push(name.to_owned()),
        None => texts.push((text, vec![name.to_owned()])),
    };
    for package in libraries(metadata)? {
        let name = format!("{} {}", text(package, "name"), text(package, "version"));
        let licence = text(package, "license");
        let _ = writeln!(page, "{name}: {licence}, {}", text(package, "repository"));
        let folder = Path::new(text(package, "manifest_path"))
            .parent()
            .context("a manifest without a folder")?;
        let mut files = Vec::new();
        licence_files(folder, &mut files)?;
        for file in &files {
            let bytes = fs::read(file).with_context(|| format!("reading {}", file.display()))?;
            let text = String::from_utf8_lossy(&bytes).replace("\r\n", "\n");
            add(text.trim().to_owned(), &name);
        }
        if files.is_empty() {
            // The noodles packages.
            ensure!(
                licence == "MIT",
                "{name} comes without the text of its licence, {licence}"
            );
            let authors: Vec<&str> = package["authors"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(Value::as_str)
                .collect();
            let text = format!(
                "MIT License (the package has no licence file; its authors are {})\n\n{MIT}",
                authors.join(", ")
            );
            add(text.trim().to_owned(), &name);
        }
    }
    if target.ends_with("-musl") {
        page.push_str("musl libc: MIT, https://musl.libc.org\n");
        add(
            format!(
                "Copyright © 2005-2020 Rich Felker, et al.\n\n{}",
                MIT.trim()
            ),
            "musl libc",
        );
    }
    for (text, names) in &texts {
        let _ = write!(
            page,
            "\n{}\n{}\n\n{text}\n",
            "=".repeat(80),
            names.join(", ")
        );
    }
    Ok(page)
}

/// Packs the program for one platform with its licences into `out`.
pub fn archive(target: &str, binary: &Path, out: &Path) -> Result<()> {
    let root = golden::repo_root()?;
    let version = version(&root)?;
    let printed = output(Command::new(fs::canonicalize(binary)?).arg("--version"))?;
    if printed.trim() != format!("{PROGRAM} {version}") {
        bail!("{} says it is {:?}", binary.display(), printed.trim());
    }
    let name = format!("{PROGRAM}-{version}-{target}");
    fs::create_dir_all(out)?;
    let folder = out.join(&name);
    fs::create_dir(&folder).with_context(|| format!("making {}", folder.display()))?;
    fs::copy(binary, folder.join(PROGRAM))?;
    for (from, to) in [
        ("crates/damageprofiler-rs/README.md", "README.md"),
        ("LICENSE", "LICENSE"),
        ("CHANGELOG.md", "CHANGELOG.md"),
    ] {
        fs::copy(root.join(from), folder.join(to)).with_context(|| format!("copying {from}"))?;
    }
    let metadata = output(
        Command::new("cargo")
            .current_dir(&root)
            .args(["metadata", "--format-version", "1", "--locked"])
            .args(["--filter-platform", target]),
    )?;
    let metadata: Value = serde_json::from_str(&metadata)?;
    fs::write(
        folder.join("LICENSES-THIRD-PARTY.txt"),
        third_party(&metadata, target)?,
    )?;
    let sysroot = output(Command::new("rustc").args(["--print", "sysroot"]))?;
    let rust = Path::new(sysroot.trim()).join("share/doc/rust/COPYRIGHT-library.html");
    fs::copy(&rust, folder.join("LICENSES-RUST.html"))
        .with_context(|| format!("copying {}", rust.display()))?;
    let file = format!("{name}.tar.gz");
    output(
        Command::new("tar")
            // No files for the extended attributes of macOS.
            .env("COPYFILE_DISABLE", "1")
            .current_dir(out)
            .args(["-czf", &file, &name]),
    )?;
    fs::remove_dir_all(&folder)?;
    println!("{}", out.join(file).display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    const CHANGELOG: &str = "# Changelog\n\nText.\n\n## Unreleased\n\n- Later.\n\n\
        ## 1.0.0 - 2027-01-31\n\n### Added\n\n- One.\n\n## 1.0.0-rc.1 - 2027-01-02\n\n- First.\n\n\
        ## 0.9.0 - soon\n\n- Zero.\n\n## 0.8.0 - 2026-12-31\n";

    #[test]
    fn every_place_has_the_same_version() {
        version(&golden::repo_root().unwrap()).unwrap();
    }

    #[test]
    fn the_notes_are_the_section_of_the_version() {
        assert_eq!(section(CHANGELOG, "1.0.0").unwrap(), "### Added\n\n- One.");
        assert_eq!(section(CHANGELOG, "1.0.0-rc.1").unwrap(), "- First.");
        for (version, problem) in [
            ("1.0", "no heading"),
            ("2.0.0", "no heading"),
            ("0.9.0", "not a date"),
            ("0.8.0", "says nothing"),
        ] {
            let error = section(CHANGELOG, version).unwrap_err().to_string();
            assert!(error.contains(problem), "{version}: {error}");
        }
    }

    #[test]
    fn a_tag_of_another_version_is_refused() {
        let root = golden::repo_root().unwrap();
        let found = obstacles(&root, &version(&root).unwrap(), "v999.0.0").unwrap();
        assert!(found[0].contains("the tag is v999.0.0"), "{found:?}");
    }

    #[test]
    fn libraries_are_those_in_the_program() {
        let package = |name: &str, source: Option<&str>| json!({"id": name, "name": name, "version": "1.0.0", "source": source});
        let metadata = json!({
            "packages": [
                package("damageprofiler-rs", None), package("damageprofiler-core", None),
                package("used", Some("registry")), package("deep", Some("registry")),
                package("only-tests", Some("registry")), package("only-build", Some("registry")),
            ],
            "resolve": {"nodes": [
                {"id": "damageprofiler-rs", "deps": [
                    {"pkg": "damageprofiler-core", "dep_kinds": [{"kind": null}]},
                    {"pkg": "only-tests", "dep_kinds": [{"kind": "dev"}]},
                ]},
                {"id": "damageprofiler-core", "deps": [
                    {"pkg": "used", "dep_kinds": [{"kind": "dev"}, {"kind": null}]},
                ]},
                {"id": "used", "deps": [
                    {"pkg": "deep", "dep_kinds": [{"kind": null}]},
                    {"pkg": "only-build", "dep_kinds": [{"kind": "build"}]},
                ]},
            ]},
        });
        let names: Vec<&str> = libraries(&metadata)
            .unwrap()
            .iter()
            .map(|p| text(p, "name"))
            .collect();
        assert_eq!(names, ["deep", "used"]);
    }

    #[test]
    fn licence_files_are_known_by_their_names() {
        for name in [
            "LICENSE",
            "license-mit",
            "COPYING",
            "UNLICENSE",
            "LICENSE.md",
            "NOTICE",
        ] {
            assert!(is_licence(name), "{name}");
        }
        for name in ["README.md", "lib.rs", "Cargo.toml"] {
            assert!(!is_licence(name), "{name}");
        }
    }
}
