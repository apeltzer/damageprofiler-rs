//! Runs the tutorials of the documentation.
//!
//! Every ```` ```sh ```` block of a page in `docs/tutorials` is run, in the order of the
//! page and in a folder of its own, with this tool built from the working
//! tree. A ```` ```text ```` block right after it is what the commands print, on
//! standard output and standard error together, and has to be the same to the
//! letter. `--write` puts what they print there.
//!
//! The pages fetch their files with `curl -L -o <name> <address>`. Here a stand-in
//! named `curl` copies the file from the datasets that `cargo xtask data fetch`
//! has verified, or from `tests/fixtures`, so that a run needs no network and an
//! address that is in neither is an error.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::process::Command;

use anyhow::{Context, Result, bail, ensure};

use crate::{data, golden};

/// The pages.
const PAGES: &str = "docs/tutorials";
/// Where they run; emptied before.
const WORK: &str = "target/tutorials";
/// Where the files of this repository are on the web.
const RAW: &str = "https://raw.githubusercontent.com/apeltzer/damageprofiler-rs/main/";

/// One block of commands.
#[derive(Debug, PartialEq)]
struct Block {
    /// The line of its first command, from 1.
    line: usize,
    commands: String,
    /// The lines of the output below it, without the fences, from 0.
    output: Option<Range<usize>>,
}

/// The blocks of commands of a page.
fn blocks(page: &str) -> Result<Vec<Block>> {
    let lines: Vec<&str> = page.lines().collect();
    let end_of = |start: usize| {
        (start..lines.len())
            .find(|&at| lines[at] == "```")
            .with_context(|| format!("the block at line {start} has no end"))
    };
    let mut found: Vec<Block> = Vec::new();
    // Whether only empty lines came since the last block of commands.
    let mut follows = false;
    let mut at = 0;
    while at < lines.len() {
        let line = lines[at].trim_start();
        if !line.starts_with("```") {
            follows &= line.is_empty();
            at += 1;
            continue;
        }
        ensure!(
            line == lines[at],
            "line {}: a block may not be indented",
            at + 1
        );
        let end = end_of(at + 1)?;
        match line {
            "```sh" => found.push(Block {
                line: at + 2,
                commands: lines[at + 1..end].join("\n"),
                output: None,
            }),
            "```text" if follows => {
                if let Some(block) = found.last_mut() {
                    block.output = Some(at + 1..end);
                }
            }
            _ => {}
        }
        follows = line == "```sh";
        at = end + 1;
    }
    Ok(found)
}

/// The page with the lines of each range replaced. The ranges are in order.
fn replaced(page: &str, outputs: &[(Range<usize>, String)]) -> String {
    let lines: Vec<&str> = page.lines().collect();
    let mut text = String::new();
    let mut at = 0;
    for (range, output) in outputs {
        for line in &lines[at..range.start] {
            text.push_str(line);
            text.push('\n');
        }
        text.push_str(output);
        at = range.end;
    }
    for line in &lines[at..] {
        text.push_str(line);
        text.push('\n');
    }
    text
}

/// The addresses that `curl` is given in a page.
fn addresses(page: &str) -> Result<Vec<String>> {
    Ok(blocks(page)?
        .iter()
        .flat_map(|block| block.commands.split_whitespace())
        .filter(|word| word.starts_with("http"))
        .map(str::to_owned)
        .collect())
}

/// The file in this working tree that an address stands for.
fn local(root: &Path, datasets: &BTreeMap<String, String>, address: &str) -> Result<PathBuf> {
    if let Some(name) = address.strip_prefix(RAW) {
        let path = root.join(name);
        ensure!(path.is_file(), "{name} is not in this repository");
        return Ok(path);
    }
    let name = datasets
        .get(address)
        .with_context(|| format!("{address} is not in data/datasets.toml"))?;
    Ok(root.join("data/cache/datasets").join(name))
}

/// The stand-in for `curl`: knows these addresses and only `-L -o NAME ADDRESS`.
fn stand_in(files: &BTreeMap<String, PathBuf>) -> String {
    let mut script = String::from(
        "#!/bin/sh\n[ \"$#\" = 4 ] && [ \"$1 $2\" = '-L -o' ] || { echo 'give curl -L -o NAME ADDRESS'; exit 2; }\ncase \"$4\" in\n",
    );
    for (address, path) in files {
        let _ = writeln!(script, "'{address}') cp '{}' \"$3\" ;;", path.display());
    }
    script.push_str("*) echo \"unknown address $4\"; exit 2 ;;\nesac\n");
    script
}

#[cfg(unix)]
fn write_program(path: &Path, text: &str) -> Result<()> {
    use std::os::unix::fs::PermissionsExt;
    fs::write(path, text)?;
    fs::set_permissions(path, fs::Permissions::from_mode(0o755))?;
    Ok(())
}

#[cfg(not(unix))]
fn write_program(_: &Path, _: &str) -> Result<()> {
    bail!("the tutorials run on Linux and macOS only")
}

/// Runs a page and says how many blocks ran, and where the output differs.
fn run_page(root: &Path, path: &Path, write: bool) -> Result<(usize, Vec<String>)> {
    let name = path
        .file_stem()
        .and_then(|name| name.to_str())
        .context("a page without a name")?;
    let page = fs::read_to_string(path)?;
    let datasets = data::by_address()?;
    let mut files = BTreeMap::new();
    for address in addresses(&page)? {
        let file = local(root, &datasets, &address)?;
        ensure!(
            file.is_file(),
            "{} is missing; run cargo xtask data fetch",
            file.display()
        );
        files.insert(address, file);
    }

    let work = root.join(WORK).join(name);
    let programs = root.join(WORK).join(format!("{name}-programs"));
    for folder in [&work, &programs] {
        if folder.exists() {
            fs::remove_dir_all(folder)?;
        }
        fs::create_dir_all(folder)?;
    }
    write_program(&programs.join("curl"), &stand_in(&files))?;
    fs::copy(
        root.join("target/release/damageprofiler-rs"),
        programs.join("damageprofiler-rs"),
    )?;
    let mut search = programs.into_os_string();
    search.push(":");
    search.push(std::env::var_os("PATH").unwrap_or_default());

    let mut outputs = Vec::new();
    let mut differences = Vec::new();
    let found = blocks(&page)?;
    let lines: Vec<&str> = page.lines().collect();
    for block in &found {
        let output = Command::new("bash")
            .arg("-ec")
            .arg(format!("exec 2>&1\n{}", block.commands))
            .current_dir(&work)
            .env("PATH", &search)
            .env("LC_ALL", "C")
            .output()
            .context("bash does not start")?;
        let printed = String::from_utf8(output.stdout)?;
        ensure!(
            output.status.success(),
            "{name}, line {}: {}\n{printed}",
            block.line,
            output.status
        );
        if let Some(range) = &block.output {
            let expected: String = lines[range.clone()]
                .iter()
                .flat_map(|line| [line, "\n"])
                .collect();
            if expected != printed {
                differences.push(format!(
                    "{name}, line {}: the page says\n{expected}and the commands print\n{printed}",
                    block.line
                ));
            }
            outputs.push((range.clone(), printed));
        }
    }
    ensure!(!found.is_empty(), "{name} has no commands");
    if write && !differences.is_empty() {
        fs::write(path, replaced(&page, &outputs))?;
    }
    Ok((found.len(), differences))
}

/// The pages, in the order of their names.
fn pages(root: &Path) -> Result<Vec<PathBuf>> {
    let mut pages = Vec::new();
    for entry in fs::read_dir(root.join(PAGES))? {
        let path = entry?.path();
        if path.extension().is_some_and(|ending| ending == "md") {
            pages.push(path);
        }
    }
    pages.sort();
    Ok(pages)
}

/// Runs every page whose name contains the text.
pub fn run(filter: Option<&str>, write: bool) -> Result<()> {
    let root = golden::repo_root()?;
    let status = Command::new("cargo")
        .args(["build", "--release", "-p", "damageprofiler-rs"])
        .current_dir(&root)
        .status()?;
    ensure!(status.success(), "the build failed");

    let mut ran = 0;
    let mut differ = 0;
    for path in pages(&root)? {
        let name = path.file_name().unwrap_or_default().to_string_lossy();
        if filter.is_some_and(|text| !name.contains(text)) {
            continue;
        }
        let (count, differences) = run_page(&root, &path, write)?;
        ran += 1;
        println!(
            "{name}: {count} blocks, {} with another output",
            differences.len()
        );
        for difference in &differences {
            println!("{difference}");
        }
        differ += differences.len();
    }
    ensure!(ran > 0, "no page has this name");
    if write && differ > 0 {
        println!("The new output is in the pages.");
    } else if differ > 0 {
        bail!("{differ} blocks print something else than the page says");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const PAGE: &str = "\
# Title

```sh
echo one
```

```text
one
```

```sh
echo two
```

Then this:

```text
no output of the block above
```
";

    #[test]
    fn output_belongs_to_the_commands_right_above_it() {
        let found = blocks(PAGE).unwrap();
        assert_eq!(found.len(), 2);
        assert_eq!((found[0].line, found[0].commands.as_str()), (4, "echo one"));
        assert_eq!(found[0].output, Some(7..8));
        assert_eq!(found[1].output, None);
    }

    #[test]
    fn new_output_replaces_the_old_and_nothing_else() {
        let new = replaced(PAGE, &[(7..8, "uno\ndue\n".into())]);
        assert_eq!(new, PAGE.replace("```text\none\n", "```text\nuno\ndue\n"));
    }

    #[test]
    fn blocks_that_could_be_skipped_unseen_are_errors() {
        assert!(blocks("```sh\necho\n").is_err());
        assert!(blocks("- item\n\n  ```sh\n  echo\n  ```\n").is_err());
    }

    #[test]
    fn every_address_of_the_pages_is_a_file_that_is_verified() {
        let root = golden::repo_root().unwrap();
        let datasets = data::by_address().unwrap();
        let pages = pages(&root).unwrap();
        assert!(pages.len() >= 5);
        for path in pages {
            let page = fs::read_to_string(&path).unwrap();
            let addresses = addresses(&page).unwrap();
            assert!(!addresses.is_empty(), "{}", path.display());
            for address in addresses {
                local(&root, &datasets, &address).unwrap();
            }
        }
    }
}
