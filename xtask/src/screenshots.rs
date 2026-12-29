//! Makes the pictures of real output in the documentation.
//!
//! `profile` and `legacy` run on small public datasets. The plots are copied into
//! `docs/images/plots`; they are the same on every platform, so `--check` can
//! compare them. `report.html`, and what `MultiQC` makes of the output of `legacy`,
//! are photographed by a browser into `docs/images/screenshots`. Such a picture
//! depends on the browser and its fonts, so `--check` looks at what was
//! photographed instead: `sources.tsv` has its checksums.

use std::collections::BTreeMap;
use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use anyhow::{Context, Result, bail, ensure};
use sha2::{Digest, Sha256};

use crate::golden;

/// Where everything is made; emptied before.
const WORK: &str = "target/screenshots";
const PLOTS: &str = "docs/images/plots";
const PICTURES: &str = "docs/images/screenshots";
const SOURCES: &str = "docs/images/screenshots/sources.tsv";

/// Files of `cargo xtask data fetch`, and the names they get here, which are seen
/// in the pictures.
const INPUTS: [(&str, &str); 4] = [
    ("jk2782-mammoth-mt/JK2782.mapped.bam", "mammoth.bam"),
    (
        "mammoth-mt-reference/Mammoth_MT_Krause.fasta",
        "mammoth.fasta",
    ),
    ("jk2802-mammoth-mt/JK2802.mapped.bam", "mammoth-2.bam"),
    (
        "jk2067-downsampled/JK2067_downsampled_s0.1.bam",
        "human.bam",
    ),
];
/// Those that `MultiQC` shows.
const SAMPLES: [&str; 3] = ["mammoth", "mammoth-2", "human"];

/// Where a browser is looked for if `CHROME` does not name one.
const BROWSERS: [&str; 5] = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    "google-chrome",
    "chromium",
    "chromium-browser",
];

/// Runs a program to its end and gives what it printed on standard output.
fn finish(command: &mut Command) -> Result<String> {
    let output = command
        .stdin(Stdio::null())
        .output()
        .with_context(|| format!("starting {command:?}"))?;
    ensure!(
        output.status.success(),
        "{command:?} failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    Ok(String::from_utf8_lossy(&output.stdout).into_owned())
}

fn checksum(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .fold(String::new(), |mut text, byte| {
            let _ = write!(text, "{byte:02x}");
            text
        })
}

/// Runs this tool on the datasets, in the folder `WORK`.
fn outputs(root: &Path, work: &Path) -> Result<()> {
    if work.exists() {
        fs::remove_dir_all(work)?;
    }
    fs::create_dir_all(work)?;
    for (from, to) in INPUTS {
        let from = root.join("data/cache/datasets").join(from);
        fs::copy(&from, work.join(to)).with_context(|| {
            format!(
                "{} is missing: cargo xtask data fetch jk2782-mammoth-mt mammoth-mt-reference \
                 jk2802-mammoth-mt jk2067-downsampled",
                from.display()
            )
        })?;
    }
    let binary = root.join("target/release/damageprofiler-rs");
    finish(Command::new(&binary).current_dir(work).args([
        "profile",
        "-i",
        "mammoth.bam",
        "-r",
        "mammoth.fasta",
        "-o",
        "results",
    ]))?;
    for sample in SAMPLES {
        finish(Command::new(&binary).current_dir(work).args([
            "legacy",
            "-i",
            &format!("{sample}.bam"),
            "-o",
            &format!("legacy/{sample}"),
        ]))?;
    }
    Ok(())
}

/// The plots of the run, by their names.
fn plots(work: &Path) -> Result<BTreeMap<String, Vec<u8>>> {
    let mut found = BTreeMap::new();
    for entry in fs::read_dir(work.join("results/plots"))? {
        let entry = entry?;
        let name = entry.file_name().to_string_lossy().into_owned();
        found.insert(name, fs::read(entry.path())?);
    }
    ensure!(!found.is_empty(), "profile wrote no plots");
    Ok(found)
}

/// What the pictures show, a line each: the picture, a file and its checksum, or
/// the version of `MultiQC`.
fn sources(work: &Path, multiqc: &str) -> Result<String> {
    let mut text = String::from("picture\tsource\tsha256_or_version\n");
    let mut line = |picture: &str, path: &str| -> Result<()> {
        let sum = checksum(&fs::read(work.join(path))?);
        writeln!(text, "{picture}\t{path}\t{sum}")?;
        Ok(())
    };
    line("report.png", "results/report.html")?;
    for sample in SAMPLES {
        line("multiqc.png", &format!("legacy/{sample}/dmgprof.json"))?;
    }
    writeln!(text, "multiqc.png\tMultiQC\t{multiqc}")?;
    Ok(text)
}

/// The program that a variable names, or the first of a list that starts.
fn program(variable: &str, candidates: &[&str]) -> Result<PathBuf> {
    if let Some(path) = env::var_os(variable) {
        return Ok(path.into());
    }
    for candidate in candidates {
        let started = Command::new(candidate)
            .arg("--version")
            .stdin(Stdio::null())
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .status();
        if started.is_ok_and(|status| status.success()) {
            return Ok(candidate.into());
        }
    }
    bail!("none of {candidates:?} is there; name the program with {variable}=...")
}

/// The page of `MultiQC` as it is photographed: in its light colours whatever the
/// system prefers, and without the greeting.
fn for_the_picture(page: &str) -> Result<String> {
    let (before, after) = page.split_once("<head>").context("no <head>")?;
    Ok(format!(
        "{before}<head><script>localStorage.setItem('mqc-theme', 'light')</script>\
         <style>#mqc_welcome {{ display: none !important }}</style>{after}"
    ))
}

/// Runs `MultiQC` on the output of `legacy`.
fn multiqc(work: &Path, version: &str) -> Result<()> {
    let program = program("MULTIQC", &["multiqc"])?;
    let found = finish(Command::new(&program).arg("--version"))?;
    ensure!(
        found.split_whitespace().last() == Some(version),
        "MultiQC {version} is pinned in reference-tools/manifest.toml, and this is {found}"
    );
    finish(Command::new(&program).current_dir(work).args([
        "--force",
        "--no-version-check",
        "--no-ai",
        "--module",
        "damageprofiler",
        "--cl-config",
        "{show_analysis_paths: false, show_analysis_time: false}",
        "--outdir",
        "multiqc",
        "legacy",
    ]))?;
    let page = work.join("multiqc/multiqc_report.html");
    let text = for_the_picture(&fs::read_to_string(&page)?)?;
    ensure!(
        !text.contains(&*work.to_string_lossy()),
        "the page of MultiQC names a folder of this computer"
    );
    fs::write(page, text)?;
    Ok(())
}

/// Photographs a page.
fn photograph(browser: &Path, work: &Path, page: &str, size: &str, to: &Path) -> Result<()> {
    if to.exists() {
        fs::remove_file(to)?;
    }
    finish(Command::new(browser).args([
        "--headless",
        "--disable-gpu",
        "--hide-scrollbars",
        "--force-color-profile=srgb",
        // Time for scripts to draw, on the clock of the page.
        "--virtual-time-budget=8000",
        &format!("--user-data-dir={}", work.join("browser").display()),
        &format!("--window-size={size}"),
        &format!("--screenshot={}", to.display()),
        &format!("file://{}", work.join(page).display()),
    ]))?;
    ensure!(to.exists(), "the browser made no {}", to.display());
    Ok(())
}

pub fn run(check: bool) -> Result<()> {
    let root = golden::repo_root()?;
    finish(Command::new("cargo").current_dir(&root).args([
        "build",
        "--release",
        "-p",
        "damageprofiler-rs",
    ]))?;
    let work = root.join(WORK);
    outputs(&root, &work)?;
    let manifest = golden::manifest(&root)?;
    let version = &manifest
        .tools
        .get("multiqc")
        .context("no MultiQC in the manifest")?
        .version;
    let plots = plots(&work)?;
    let sources = sources(&work, version)?;

    if check {
        for (name, plot) in &plots {
            ensure!(
                fs::read(root.join(PLOTS).join(name)).is_ok_and(|old| old == *plot),
                "{PLOTS}/{name} is out of date: run cargo xtask screenshots and commit what it writes"
            );
        }
        println!("{} plots are up to date", plots.len());
        if fs::read_to_string(root.join(SOURCES))? == sources {
            println!("the screenshots show the output of this version");
        } else {
            println!(
                "note: the screenshots show older output; make them again before a release, with \
                 cargo xtask screenshots"
            );
        }
        return Ok(());
    }

    multiqc(&work, version)?;
    let browser = program("CHROME", &BROWSERS)?;
    fs::create_dir_all(root.join(PLOTS))?;
    fs::create_dir_all(root.join(PICTURES))?;
    for (page, size, name) in [
        ("results/report.html", "1100,1620", "report.png"),
        ("multiqc/multiqc_report.html", "1300,1640", "multiqc.png"),
    ] {
        photograph(&browser, &work, page, size, &root.join(PICTURES).join(name))?;
    }
    for (name, plot) in &plots {
        fs::write(root.join(PLOTS).join(name), plot)?;
    }
    fs::write(root.join(SOURCES), sources)?;
    println!("{} plots and 2 screenshots written", plots.len());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_page_is_changed_before_its_own_scripts() {
        let page = for_the_picture("<html><head><script>theirs()</script></head></html>").unwrap();
        assert!(page.find("mqc-theme").unwrap() < page.find("theirs").unwrap());
        assert!(for_the_picture("<html></html>").is_err());
    }

    #[test]
    fn every_picture_has_a_source_and_is_on_a_page() {
        let root = golden::repo_root().unwrap();
        let sources = fs::read_to_string(root.join(SOURCES)).unwrap();
        let mut pages = String::new();
        for folder in ["docs", "docs/tutorials", "docs/migration"] {
            for entry in fs::read_dir(root.join(folder)).unwrap() {
                let path = entry.unwrap().path();
                if path.extension().is_some_and(|ending| ending == "md") {
                    pages.push_str(&fs::read_to_string(path).unwrap());
                }
            }
        }
        for (folder, sourced) in [(PLOTS, false), (PICTURES, true)] {
            for entry in fs::read_dir(root.join(folder)).unwrap() {
                let name = entry.unwrap().file_name().into_string().unwrap();
                if name == "sources.tsv" {
                    continue;
                }
                assert!(pages.contains(&format!("/{name})")), "{name} is on no page");
                assert!(
                    !sourced || sources.contains(&format!("\n{name}\t")),
                    "{name}"
                );
            }
        }
    }
}
