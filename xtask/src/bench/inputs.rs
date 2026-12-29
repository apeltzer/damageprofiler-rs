//! `cargo xtask bench prepare`: makes the inputs of the benchmark, by the
//! recipes of the manifest and `benchmarks/prepare.sh`, and describes them.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::io::Read as _;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail, ensure};
use serde::{Deserialize, Serialize};

use super::{
    INPUT_ENVIRONMENT, Input, Manifest, OURS, Places, Programs, Step, compare, digest, load,
    quietly, ready, try_one,
};
use crate::golden;

/// What is in an input, kept next to it as `description.json`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub(super) struct Description {
    /// SHA-256 of the lines of `make`, and of `prepare.sh` if they run it.
    recipe: String,
    pub(super) reads: u64,
    pub(super) bytes: u64,
    pub(super) references: u64,
    pub(super) reference_bases: u64,
    /// SHA-256 of the records as SAM, without header: a BAM file of another
    /// machine can differ in its header and compression.
    records_sha256: String,
}

/// What the report needs of an input, from the record.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub(super) struct Described {
    pub(super) reads: u64,
}

const DESCRIBED: &str = "benchmarks/inputs.json";

pub(super) fn described(root: &Path) -> Result<BTreeMap<String, Described>> {
    let text = fs::read_to_string(root.join(DESCRIBED))
        .context("run `cargo xtask bench prepare --record` first")?;
    Ok(serde_json::from_str(&text)?)
}

fn find<'a>(manifest: &'a Manifest, id: &str) -> Result<&'a Input> {
    manifest
        .input
        .iter()
        .find(|i| i.id == id)
        .with_context(|| format!("there is no input `{id}`"))
}

fn folder(places: &Places, id: &str) -> PathBuf {
    places.cache.join("inputs").join(id)
}

/// What identifies the way an input is made, that it is made from included.
fn recipe(places: &Places, manifest: &Manifest, input: &Input) -> Result<String> {
    let mut text = input.make.join("\n");
    if text.contains("$PREPARE") {
        text += &fs::read_to_string(places.root.join("benchmarks/prepare.sh"))?;
    }
    if let Some(from) = &input.from {
        text += &recipe(places, manifest, find(manifest, from)?)?;
    }
    Ok(digest(text.as_bytes()))
}

/// The description of an input that is there and made by the present recipe.
pub(super) fn description(
    places: &Places,
    manifest: &Manifest,
    id: &str,
) -> Result<Option<Description>> {
    let Ok(text) = fs::read_to_string(folder(places, id).join("description.json")) else {
        return Ok(None);
    };
    let found: Description = serde_json::from_str(&text)?;
    Ok((found.recipe == recipe(places, manifest, find(manifest, id)?)?).then_some(found))
}

/// Makes an input, unless it is there from the same recipe.
pub(super) fn make_input(
    places: &Places,
    programs: &Programs,
    manifest: &Manifest,
    id: &str,
) -> Result<PathBuf> {
    let input = find(manifest, id)?;
    let folder = folder(places, id);
    if description(places, manifest, id)?.is_some() {
        return Ok(folder);
    }
    // Another call may be making it: wait, and look again.
    fs::create_dir_all(places.cache.join("inputs"))?;
    let lock = fs::File::create(folder.with_extension("lock"))?;
    lock.lock()?;
    if description(places, manifest, id)?.is_some() {
        return Ok(folder);
    }
    if let Some(from) = &input.from {
        make_input(places, programs, manifest, from)?;
    }
    println!("making input {id}");
    if folder.exists() {
        fs::remove_dir_all(&folder)?;
    }
    fs::create_dir_all(&folder)?;
    let shell = |line: &str| {
        quietly(
            &mut programs.shell(INPUT_ENVIRONMENT, line, &folder),
            &format!("input {id}: `{line}`"),
        )
    };
    for line in &input.make {
        shell(line).with_context(|| {
            format!(
                "are the datasets there? `cargo xtask data fetch --large {}`",
                input.datasets.join(" ")
            )
        })?;
    }
    let number = |line: &str| -> Result<u64> {
        let output = shell(line)?;
        String::from_utf8_lossy(&output.stdout)
            .trim()
            .parse()
            .with_context(|| format!("`{line}` gives no number"))
    };
    let checksum = shell("samtools view -@ 4 -T reference.fa reads.bam | shasum -a 256")?;
    let found = Description {
        recipe: recipe(places, manifest, input)?,
        reads: number("samtools view -@ 4 -c reads.bam")?,
        bytes: fs::metadata(folder.join("reads.bam"))?.len(),
        references: number("wc -l < reference.fa.fai")?,
        reference_bases: number("awk '{ s += $2 } END { printf \"%.0f\", s }' reference.fa.fai")?,
        records_sha256: String::from_utf8_lossy(&checksum.stdout)
            .split_whitespace()
            .next()
            .context("no checksum")?
            .to_owned(),
    };
    ensure!(found.reads > 0, "input {id} has no reads");
    ensure!(
        number("samtools view -@ 4 -c -f 4 reads.bam")? == 0,
        "input {id} has unmapped reads"
    );
    fs::write(
        folder.join("description.json"),
        serde_json::to_string_pretty(&found)? + "\n",
    )?;
    Ok(folder)
}

/// What came of DamageProfiler 1.1 and `legacy` on an input, kept next to it
/// as `verified.json`.
#[derive(Debug, Serialize, Deserialize)]
struct Verified {
    recipe: String,
    same: bool,
    detail: String,
}

fn verified(places: &Places, id: &str, recipe: &str) -> Result<Option<Verified>> {
    let Ok(text) = fs::read_to_string(folder(places, id).join("verified.json")) else {
        return Ok(None);
    };
    let found: Verified = serde_json::from_str(&text)?;
    Ok((found.recipe == recipe).then_some(found))
}

fn is_cram(path: &Path) -> Result<bool> {
    let mut start = Vec::new();
    fs::File::open(path)?.take(4).read_to_end(&mut start)?;
    Ok(start == b"CRAM")
}

/// The command, reading `reads.cram` if that is what the file is: DamageProfiler
/// opens a file by the end of its name.
fn named(command: &Step, cram: bool) -> Step {
    let mut command = command.clone();
    if cram {
        command.given.push("ln -s reads.bam reads.cram".into());
        for line in &mut command.run {
            *line = line.replace("reads.bam", "reads.cram");
        }
    }
    command
}

/// Runs DamageProfiler 1.1 and `legacy` as users start them, and compares
/// their files byte for byte.
fn verify(places: &Places, programs: &Programs, manifest: &Manifest, id: &str) -> Result<()> {
    let theirs = manifest
        .command
        .iter()
        .find(|c| c.id == "t2-damageprofiler")
        .context("there is no command `t2-damageprofiler`")?;
    let ours = manifest
        .command
        .iter()
        .find(|c| c.tool == OURS && theirs.counterpart.as_ref() == Some(&c.id))
        .context("it has no counterpart")?;
    let input = folder(places, id);
    let cram = is_cram(&input.join("reads.bam"))?;
    let (theirs, ours) = (named(theirs, cram), named(ours, cram));
    let work = places.root.join("benchmarks/work/verify").join(id);
    let (at, of) = (work.join(&theirs.id), work.join(&ours.id));
    let (first, second) = std::thread::scope(|scope| {
        let first = scope.spawn(|| try_one(&theirs, programs, &input, &at, 1));
        let second = try_one(&ours, programs, &input, &of, 1);
        (first.join(), second)
    });
    if let Some(problem) = second? {
        bail!("{id}: {problem}");
    }
    let first = first.map_err(|_| anyhow::anyhow!("a run panicked"))??;
    let (same, detail) = if first.is_some() {
        // The whole message is in the folder of the command.
        (false, "DamageProfiler 1.1 did not finish".to_owned())
    } else {
        let found = compare::compare(programs, &theirs, (&at, &of), id, 1)?;
        (found.passes(), found.detail)
    };
    println!("  {id}: {detail}");
    let found = Verified {
        recipe: recipe(places, manifest, find(manifest, id)?)?,
        same,
        detail,
    };
    fs::write(
        input.join("verified.json"),
        serde_json::to_string_pretty(&found)? + "\n",
    )?;
    Ok(())
}

pub fn prepare(ids: &[String], write_record: bool, with_verify: bool) -> Result<()> {
    let root = golden::repo_root()?;
    let manifest = load(&root)?;
    for id in ids {
        find(&manifest, id)?;
    }
    let (places, programs) = ready(&root, &manifest)?;
    for input in &manifest.input {
        if (ids.is_empty() && !write_record) || ids.contains(&input.id) {
            make_input(&places, &programs, &manifest, &input.id)?;
        }
    }
    let mut found = Vec::new();
    let mut differ = 0;
    for input in &manifest.input {
        if let Some(description) = description(&places, &manifest, &input.id)? {
            println!("  {:<24} {:>12} reads", input.id, description.reads);
            let wanted = ids.is_empty() || ids.contains(&input.id);
            if with_verify && wanted && verified(&places, &input.id, &description.recipe)?.is_none()
            {
                verify(&places, &programs, &manifest, &input.id)?;
            }
            let verified = verified(&places, &input.id, &description.recipe)?;
            differ += usize::from(verified.as_ref().is_some_and(|v| !v.same));
            found.push((input, description, verified));
        }
    }
    if write_record {
        fs::write(root.join("benchmarks/inputs.md"), record(&found))?;
        let described: BTreeMap<&str, Described> = found
            .iter()
            .map(|(input, d, _)| (input.id.as_str(), Described { reads: d.reads }))
            .collect();
        fs::write(
            root.join(DESCRIBED),
            serde_json::to_string_pretty(&described)? + "\n",
        )?;
        println!("wrote benchmarks/inputs.md and {DESCRIBED}");
    }
    ensure!(
        differ == 0,
        "on {differ} inputs `legacy` and DamageProfiler 1.1 did not write the same; \
         see benchmarks/work/verify"
    );
    Ok(())
}

/// 1234567 as 1,234,567.
pub(super) fn grouped(number: u64) -> String {
    let digits = number.to_string();
    let mut text = String::new();
    for (n, digit) in digits.chars().enumerate() {
        if n > 0 && (digits.len() - n).is_multiple_of(3) {
            text.push(',');
        }
        text.push(digit);
    }
    text
}

fn record(found: &[(&Input, Description, Option<Verified>)]) -> String {
    let mut text = "# Inputs of the benchmark\n\n\
        Written by `cargo xtask bench prepare --verify --record`. The recipes are in \
        [manifest.toml](manifest.toml) and [prepare.sh](prepare.sh). The checksum is that of the \
        records as `samtools view` prints them. The last column compares the nine text files and \
        `dmgprof.json` of DamageProfiler 1.1 with those of `legacy`, byte for byte.\n\n\
        | Input | What it is | Reads | Size in MB | Sequences | Bases of the reference | SHA-256 of the records | DamageProfiler 1.1 and `legacy` |\n\
        | --- | --- | ---: | ---: | ---: | ---: | --- | --- |\n"
        .to_owned();
    for (input, d, verified) in found {
        let _ = writeln!(
            text,
            "| `{}` | {} | {} | {}.{} | {} | {} | `{}` | {} |",
            input.id,
            input.description,
            grouped(d.reads),
            grouped(d.bytes / 1_000_000),
            d.bytes / 100_000 % 10,
            grouped(d.references),
            grouped(d.reference_bases),
            d.records_sha256,
            verified
                .as_ref()
                .map_or("not run", |verified| verified.detail.as_str())
        );
    }
    text
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_are_grouped() {
        assert_eq!(grouped(0), "0");
        assert_eq!(grouped(999), "999");
        assert_eq!(grouped(1000), "1,000");
        assert_eq!(grouped(869_739_005), "869,739,005");
    }

    /// An input is made again when its recipe, or that of the input it is
    /// made from, changes.
    #[test]
    fn a_recipe_covers_what_it_is_made_from() {
        let root = golden::repo_root().unwrap();
        let places = Places::new(&root);
        let of = |id: &str, change: &dyn Fn(&mut Input)| {
            let mut manifest = load(&root).unwrap();
            for input in &mut manifest.input {
                change(input);
            }
            recipe(&places, &manifest, find(&manifest, id).unwrap()).unwrap()
        };
        let same = |_: &mut Input| {};
        let motala = |i: &mut Input| {
            if i.id == "motala12" {
                i.make.push("true".into());
            }
        };
        assert_eq!(of("motala12-1m", &same), of("motala12-1m", &same));
        assert_ne!(of("motala12-1m", &same), of("motala12-10m", &same));
        assert_ne!(of("motala12-1m", &same), of("motala12-1m", &motala));
        assert_ne!(
            of("motala12-10m-cram", &same),
            of("motala12-10m-cram", &motala)
        );
        assert_eq!(of("tu7", &same), of("tu7", &motala));
    }

    #[test]
    fn a_cram_file_gets_its_name() {
        let manifest = load(&golden::repo_root().unwrap()).unwrap();
        let command = manifest.command.iter().find(|c| c.id == "t2-legacy");
        let command = command.unwrap();
        assert_eq!(named(command, false).run, command.run);
        let cram = named(command, true);
        assert!(cram.run[0].contains("-i reads.cram") && !cram.run[0].contains("reads.bam"));
        assert_eq!(cram.given.len(), 1);
        let file = std::env::temp_dir().join(format!("xtask-cram-{}", std::process::id()));
        fs::write(&file, b"CRAM\x03").unwrap();
        assert!(is_cram(&file).unwrap());
        fs::write(&file, b"\x1f\x8b").unwrap();
        assert!(!is_cram(&file).unwrap());
        fs::remove_file(file).unwrap();
    }

    /// What was found on an input that has been made anew since says nothing.
    #[test]
    fn a_result_belongs_to_its_recipe() {
        let root = std::env::temp_dir().join(format!("xtask-verified-{}", std::process::id()));
        let places = Places::new(&root);
        fs::create_dir_all(folder(&places, "x")).unwrap();
        assert!(verified(&places, "x", "1").unwrap().is_none());
        fs::write(
            folder(&places, "x").join("verified.json"),
            r#"{"recipe":"1","same":true,"detail":"d"}"#,
        )
        .unwrap();
        assert!(verified(&places, "x", "1").unwrap().unwrap().same);
        assert!(verified(&places, "x", "2").unwrap().is_none());
        fs::remove_dir_all(root).unwrap();
    }
}
