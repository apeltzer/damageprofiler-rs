//! `cargo xtask bench prepare`: makes the inputs of the benchmark, by the
//! recipes of the manifest and `benchmarks/prepare.sh`, and describes them.

use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;

use anyhow::{Context, Result, ensure};
use serde::{Deserialize, Serialize};

use super::{INPUT_ENVIRONMENT, Input, Manifest, Places, Programs, digest, load, quietly, ready};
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

pub fn prepare(ids: &[String], write_record: bool) -> Result<()> {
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
    for input in &manifest.input {
        if let Some(description) = description(&places, &manifest, &input.id)? {
            println!("  {:<24} {:>12} reads", input.id, description.reads);
            found.push((input, description));
        }
    }
    if write_record {
        fs::write(root.join("benchmarks/inputs.md"), record(&found))?;
        println!("wrote benchmarks/inputs.md");
    }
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

fn record(found: &[(&Input, Description)]) -> String {
    let mut text = "# Inputs of the benchmark\n\n\
        Written by `cargo xtask bench prepare --record`. The recipes are in \
        [manifest.toml](manifest.toml) and [prepare.sh](prepare.sh). The checksum is that of the \
        records as `samtools view` prints them.\n\n\
        | Input | What it is | Reads | Size in MB | Sequences | Bases of the reference | SHA-256 of the records |\n\
        | --- | --- | ---: | ---: | ---: | ---: | --- |\n"
        .to_owned();
    for (input, d) in found {
        let _ = writeln!(
            text,
            "| `{}` | {} | {} | {}.{} | {} | {} | `{}` |",
            input.id,
            input.description,
            grouped(d.reads),
            grouped(d.bytes / 1_000_000),
            d.bytes / 100_000 % 10,
            grouped(d.references),
            grouped(d.reference_bases),
            d.records_sha256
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
}
