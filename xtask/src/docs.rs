//! Writes the command reference, `docs/commands`, from what the program prints.
//!
//! Each page has the options of one command as tables, made from its `--help`,
//! and a picture of what `-h` shows in a terminal of 100 columns, in the
//! program's own colours. A word of the help that is on no table is an error, so
//! a form that the reader here does not know cannot get lost unseen.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::process::{Command, Stdio};

use anyhow::{Context, Result, bail, ensure};

use crate::golden;

/// Where the pages go.
const PAGES: &str = "docs/commands";
/// Where the pictures go, seen from the pages.
const PICTURES: &str = "../images/help";
/// Columns of the terminal in the pictures.
const COLUMNS: usize = 100;

/// A command, with the pages that say more about it.
const COMMANDS: [(&str, &str); 7] = [
    (
        "profile",
        "[What it writes](../profile-output.md) · Tutorials: [a single genome](../tutorials/single-genome.md), [many references](../tutorials/many-references.md), [UDG and single-stranded libraries](../tutorials/library-types.md)",
    ),
    (
        "legacy",
        "[Differences from DamageProfiler 1.1](../deviations.md)",
    ),
    (
        "report",
        "[What it draws](../profile-output.md#drawing-again-report)",
    ),
    (
        "fit",
        "[What it writes](../fit-output.md) · Tutorial: [many references](../tutorials/many-references.md)",
    ),
    (
        "score",
        "[What it writes](../score-output.md) · Tutorial: [finding ancient reads](../tutorials/pmd-filtering.md)",
    ),
    (
        "rescale",
        "[What it writes](../rescale-output.md) · Tutorial: [rescaling base qualities](../tutorials/rescaling.md)",
    ),
    (
        "trim",
        "[What it writes](../trim-output.md) · Tutorial: [UDG and single-stranded libraries](../tutorials/library-types.md)",
    ),
];

/// One option of a command.
#[derive(Debug, Default, PartialEq)]
struct Opt {
    /// As the help names it: `-i, --input <FILE>`.
    name: String,
    text: Vec<String>,
    /// The values it can have, with what each means, which can be empty.
    values: Vec<(String, String)>,
    default: String,
}

/// What `--help` of a command says.
#[derive(Debug, Default, PartialEq)]
struct Help {
    about: String,
    usage: String,
    /// The headings with their options.
    sections: Vec<(String, Vec<Opt>)>,
    /// What comes after the options.
    after: Vec<String>,
}

/// Takes `[<key>: …]` from the end of a text.
fn bracket(text: &mut String, key: &str) -> Option<String> {
    let start = text.rfind(&format!("[{key}: "))?;
    let inner = text[start..].strip_suffix(']')?;
    let value = inner[key.len() + 3..].to_owned();
    text.truncate(start);
    text.truncate(text.trim_end().len());
    Some(value)
}

/// Reads a help text in which no line is broken for its length.
fn read(help: &str) -> Result<Help> {
    let mut read = Help::default();
    let mut in_values = false;
    for line in help.lines().filter(|line| !line.trim().is_empty()) {
        let text = line.trim();
        let indent = line.len() - line.trim_start().len();
        if let Some(usage) = line.strip_prefix("Usage: ") {
            usage.clone_into(&mut read.usage);
        } else if read.usage.is_empty() {
            ensure!(read.about.is_empty(), "two lines before the usage: {text}");
            text.clone_into(&mut read.about);
        } else if indent == 0 {
            if let Some(heading) = text.strip_suffix(':') {
                read.sections.push((heading.to_owned(), Vec::new()));
            } else {
                read.after.push(text.to_owned());
            }
        } else {
            let (_, options) = read.sections.last_mut().context("text before a heading")?;
            if indent <= 6 && text.starts_with('-') {
                in_values = false;
                // The short form has the text on the same line.
                let (name, rest) = text.split_once("  ").unwrap_or((text, ""));
                options.push(Opt {
                    name: name.to_owned(),
                    ..Opt::default()
                });
                if rest.is_empty() {
                    continue;
                }
                let option = options.last_mut().context("just added")?;
                option.text.push(rest.trim().to_owned());
                continue;
            }
            let option = options
                .last_mut()
                .with_context(|| format!("not an option: {text}"))?;
            if text == "Possible values:" {
                in_values = true;
            } else if let Some(value) = text.strip_prefix("- ").filter(|_| in_values) {
                let (value, meaning) = value.split_once(':').unwrap_or((value, ""));
                option
                    .values
                    .push((value.to_owned(), meaning.trim().to_owned()));
            } else {
                in_values = false;
                let mut text = text.to_owned();
                if let Some(values) = bracket(&mut text, "possible values") {
                    option.values = values
                        .split(", ")
                        .map(|value| (value.to_owned(), String::new()))
                        .collect();
                }
                if let Some(default) = bracket(&mut text, "default") {
                    option.default = default;
                }
                if !text.is_empty() {
                    option.text.push(text);
                }
            }
        }
    }
    ensure!(!read.usage.is_empty(), "no usage in the help");
    Ok(read)
}

/// A text of the help in a cell of a table. What is code in it is marked: options,
/// and what the help has in backticks already.
fn cell(text: &str) -> String {
    let mut marked = Vec::new();
    for word in text.split(' ') {
        let core = word.trim_matches(|c: char| ",.;:()".contains(c));
        let option = core.starts_with("--") && core.len() > 2;
        let quote = |inside: &str| word.replacen(inside, &format!("`{inside}`"), 1);
        marked.push(if option && !word.contains('`') {
            quote(core)
        } else {
            word.to_owned()
        });
    }
    let mut code = false;
    marked.join(" ").chars().fold(String::new(), |mut out, c| {
        if c == '`' {
            code = !code;
        }
        match c {
            '|' => out.push_str("\\|"),
            '<' if !code => out.push_str("&lt;"),
            '*' | '_' if !code => {
                out.push('\\');
                out.push(c);
            }
            _ => out.push(c),
        }
        out
    })
}

/// The tables of a page.
fn tables(help: &Help) -> String {
    let mut out = String::new();
    for (heading, options) in &help.sections {
        let _ = write!(
            out,
            "## {heading}\n\n| Option | Meaning | Default |\n| --- | --- | --- |\n"
        );
        for option in options {
            let mut meaning: Vec<String> = option.text.iter().map(|text| cell(text)).collect();
            if option.values.iter().all(|(_, meaning)| meaning.is_empty()) {
                if !option.values.is_empty() {
                    let values: Vec<String> = option
                        .values
                        .iter()
                        .map(|(value, _)| format!("`{value}`"))
                        .collect();
                    meaning.push(format!("Possible values: {}", values.join(", ")));
                }
            } else {
                for (value, text) in &option.values {
                    meaning.push(format!("`{value}`: {}", cell(text)));
                }
            }
            let default = if option.default.is_empty() {
                String::new()
            } else {
                format!("`{}`", option.default)
            };
            let _ = writeln!(
                out,
                "| `{}` | {} | {default} |",
                option.name.replace('|', "\\|"),
                meaning.join("<br>")
            );
        }
        out.push('\n');
    }
    for text in &help.after {
        let _ = write!(out, "{}\n\n", cell(text));
    }
    out
}

/// The words of a text, to compare a page with the help it comes from.
fn words(text: &str) -> Vec<String> {
    text.replace("<br>", " ")
        .replace("&lt;", "<")
        .replace('\\', "")
        .split(|c: char| c.is_whitespace() || "`[]|,:;()".contains(c))
        .filter(|word| word.chars().any(char::is_alphanumeric))
        .map(|word| word.trim_end_matches('.').to_owned())
        .collect()
}

/// Fails if a word of the help is on the page less often than in the help.
fn nothing_lost(help: &str, page: &str) -> Result<()> {
    let mut count: BTreeMap<String, i64> = BTreeMap::new();
    for word in words(page) {
        *count.entry(word).or_default() += 1;
    }
    // What the tables and their headings say in another way.
    let help = [
        "Usage: ",
        "Possible values:",
        "possible values:",
        "[default:",
    ]
    .iter()
    .fold(help.to_owned(), |help, label| help.replace(label, ""));
    for word in words(&help) {
        let left = count.entry(word.clone()).or_default();
        *left -= 1;
        ensure!(*left >= 0, "\"{word}\" of the help is not on the page");
    }
    Ok(())
}

/// A piece of a line in one style.
#[derive(Debug, PartialEq)]
struct Span {
    text: String,
    bold: bool,
    underlined: bool,
}

/// Splits a line at its escape sequences for bold and underlined text.
fn spans(line: &str) -> Result<Vec<Span>> {
    let (mut bold, mut underlined) = (false, false);
    let mut found = Vec::new();
    for (number, part) in line.split("\x1b[").enumerate() {
        let text = if number == 0 {
            part
        } else {
            let (code, text) = part.split_once('m').context("not a style")?;
            match code {
                "0" => (bold, underlined) = (false, false),
                "1" => bold = true,
                "4" => underlined = true,
                _ => bail!("the style {code} has no picture yet"),
            }
            text
        };
        if !text.is_empty() {
            found.push(Span {
                text: text.to_owned(),
                bold,
                underlined,
            });
        }
    }
    Ok(found)
}

/// A picture of a terminal, in which a command was run.
fn picture(command: &str, output: &str) -> Result<String> {
    const LINE: usize = 18;
    const TOP: usize = 58;
    // Of a letter at 13 pixels, in any of the usual fonts of fixed width.
    let across = |columns: usize| columns * 39 / 5;
    let lines: Vec<&str> = std::iter::once("")
        .chain(output.trim_end().lines())
        .collect();
    let width = across(COLUMNS) + 40;
    let height = TOP + LINE * lines.len() + 12;
    let mut svg = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {width} {height}\" width=\"{width}\" height=\"{height}\" role=\"img\" aria-label=\"What {command} prints\">\n\
         <style>text {{ font: 13px ui-monospace, Menlo, Consolas, 'DejaVu Sans Mono', monospace; fill: #d6deeb; white-space: pre; }} .b {{ font-weight: 700; fill: #ffffff; }} .u {{ text-decoration: underline; }} .p {{ fill: #7fdbca; }}</style>\n\
         <rect width=\"{width}\" height=\"{height}\" rx=\"8\" fill=\"#1b2230\"/>\n\
         <circle cx=\"20\" cy=\"18\" r=\"5\" fill=\"#ff5f57\"/><circle cx=\"38\" cy=\"18\" r=\"5\" fill=\"#febc2e\"/><circle cx=\"56\" cy=\"18\" r=\"5\" fill=\"#28c840\"/>\n"
    );
    let mut piece = |column: usize, line: usize, class: &str, text: &str| {
        let shown = text.trim_start();
        let column = column + text.chars().count() - shown.chars().count();
        let shown = shown.trim_end();
        if !shown.is_empty() {
            let _ = writeln!(
                svg,
                "<text x=\"{}\" y=\"{}\" textLength=\"{}\"{class}>{}</text>",
                20 + across(column),
                TOP + LINE * line,
                across(shown.chars().count()).max(1),
                shown
                    .replace('&', "&amp;")
                    .replace('<', "&lt;")
                    .replace('>', "&gt;")
            );
        }
    };
    piece(0, 0, " class=\"p\"", "$");
    piece(2, 0, " class=\"b\"", command);
    for (number, line) in lines.iter().enumerate().skip(1) {
        let mut column = 0;
        for span in spans(line)? {
            let class = match (span.bold, span.underlined) {
                (false, false) => "",
                (true, false) => " class=\"b\"",
                (false, true) => " class=\"u\"",
                (true, true) => " class=\"b u\"",
            };
            piece(column, number, class, &span.text);
            column += span.text.chars().count();
        }
        ensure!(column <= COLUMNS, "a line of {command} is too long: {line}");
    }
    svg.push_str("</svg>\n");
    Ok(svg)
}

/// What the program prints for these arguments in a terminal of this width.
fn printed(root: &Path, arguments: &[&str], columns: usize, styled: bool) -> Result<String> {
    let mut command = Command::new(root.join("target/release/damageprofiler-rs"));
    command
        .args(arguments)
        .env("COLUMNS", columns.to_string())
        .env_remove("NO_COLOR")
        .env_remove("CLICOLOR_FORCE")
        .stdin(Stdio::null());
    if styled {
        command.env("CLICOLOR_FORCE", "1");
    }
    let output = command.output()?;
    ensure!(output.status.success(), "{arguments:?}: {}", output.status);
    ensure!(output.stderr.is_empty(), "{arguments:?} wrote a message");
    Ok(String::from_utf8(output.stdout)?)
}

const MADE: &str = "<!-- Written by `cargo xtask docs` from the program's help. Change the help, not this page. -->\n\n";

/// Every file of the reference, by its path from the repository.
fn files(root: &Path) -> Result<BTreeMap<String, String>> {
    let mut files = BTreeMap::new();
    let mut add_picture = |name: &str, arguments: &[&str]| -> Result<String> {
        let command = format!("damageprofiler-rs {}", arguments.join(" "));
        let svg = picture(&command, &printed(root, arguments, COLUMNS, true)?)?;
        files.insert(format!("docs/images/help/{name}.svg"), svg);
        Ok(format!(
            "![`{command}` in a terminal]({PICTURES}/{name}.svg)\n"
        ))
    };

    let mut index = format!(
        "{MADE}# Commands\n\n{}\n| Command | What it does |\n| --- | --- |\n",
        add_picture("damageprofiler-rs", &["--help"])?
    );
    let mut pages = Vec::new();
    for (name, more) in COMMANDS {
        let help = printed(root, &[name, "--help"], 100_000, false)?;
        let shown = add_picture(name, &[name, "-h"])?;
        let page = if name == "legacy" {
            // Its help is written by hand and has no fixed form.
            let (about, rest) = help.split_once('\n').context("no text")?;
            let _ = writeln!(index, "| [`{name}`]({name}.md) | {} |", cell(about));
            format!(
                "{MADE}# `{name}`\n\n{}\n\n{more}\n\n```text\n{}\n```\n",
                cell(about),
                rest.trim()
            )
        } else {
            let read = read(&help).with_context(|| name.to_owned())?;
            let _ = writeln!(index, "| [`{name}`]({name}.md) | {} |", cell(&read.about));
            let page = format!(
                "{MADE}# `{name}`\n\n{}.\n\n{more}\n\n```text\n{}\n```\n\n{}## In a terminal\n\n`-h` shows this summary, `--help` the full text above.\n\n{shown}",
                cell(&read.about),
                read.usage,
                tables(&read)
            );
            nothing_lost(&help, &page).with_context(|| name.to_owned())?;
            page
        };
        pages.push((format!("{PAGES}/{name}.md"), page));
    }
    index.push_str(
        "\n## Exit codes\n\n| Code | Meaning |\n| ---: | --- |\n| 0 | Success, also if no read was counted |\n| 1 | Wrong command line |\n| 2 | Input that is missing, cannot be read or does not fit |\n| 3 | Something that is not supported |\n",
    );
    files.insert(format!("{PAGES}/index.md"), index);
    files.extend(pages);
    Ok(files)
}

/// Writes the reference, or fails if it is not what the program says.
pub fn run(check: bool) -> Result<()> {
    let root = golden::repo_root()?;
    let status = Command::new("cargo")
        .args(["build", "--release", "-p", "damageprofiler-rs"])
        .current_dir(&root)
        .status()?;
    ensure!(status.success(), "the build failed");
    let mut stale = 0;
    let files = files(&root)?;
    for (name, text) in &files {
        let path = root.join(name);
        if fs::read_to_string(&path).is_ok_and(|old| old == *text) {
            continue;
        }
        stale += 1;
        println!(
            "{name} {}",
            if check { "is out of date" } else { "written" }
        );
        if !check {
            fs::create_dir_all(path.parent().context("no folder")?)?;
            fs::write(path, text)?;
        }
    }
    ensure!(
        !check || stale == 0,
        "run cargo xtask docs and commit what it writes"
    );
    println!("{} files, {stale} changed", files.len());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const HELP: &str = "\
Do it

Usage: tool do [OPTIONS]

Options:
  -i, --input <FILE>
          The file, or - for none

      --kind <KIND>
          Which kind; see --input

          Possible values:
          - a: The first
          - b: The second
          
          [default: a]

      --format <FORMAT>
          Its format
          
          [possible values: sam, bam]

More:
      --short <N>  On one line

A last sentence.
";

    #[test]
    fn every_form_of_an_option_is_read() {
        let help = read(HELP).unwrap();
        assert_eq!(help.about, "Do it");
        assert_eq!(help.usage, "tool do [OPTIONS]");
        assert_eq!(help.after, ["A last sentence."]);
        let (heading, options) = &help.sections[0];
        assert_eq!(heading, "Options");
        assert_eq!(options[0].name, "-i, --input <FILE>");
        assert_eq!(options[1].default, "a");
        assert_eq!(options[1].values[1], ("b".into(), "The second".into()));
        assert_eq!(options[2].values.len(), 2);
        assert_eq!(options[2].text, ["Its format"]);
        assert_eq!(help.sections[1].1[0].text, ["On one line"]);
        nothing_lost(
            HELP,
            &format!("{} {} {}", help.about, help.usage, tables(&help)),
        )
        .unwrap();
    }

    #[test]
    fn a_word_that_is_lost_is_an_error() {
        let mut help = read(HELP).unwrap();
        help.sections[0].1[1].values.pop();
        let page = format!("{} {} {}", help.about, help.usage, tables(&help));
        assert!(nothing_lost(HELP, &page).is_err());
    }

    #[test]
    fn text_does_not_break_a_table() {
        assert_eq!(
            cell("a|b <x> `c<d` --by, a_b"),
            "a\\|b &lt;x> `c<d` `--by`, a\\_b"
        );
    }

    #[test]
    fn styles_are_told_apart() {
        let found = spans("\x1b[1m\x1b[4mUsage:\x1b[0m x").unwrap();
        assert_eq!(found.len(), 2);
        assert!(found[0].bold && found[0].underlined);
        assert!(!found[1].bold && found[1].text == " x");
        assert!(spans("\x1b[35mx").is_err());
    }

    #[test]
    fn a_line_beyond_the_window_is_an_error() {
        assert!(picture("x", &"a".repeat(COLUMNS + 1)).is_err());
        assert!(picture("x", &"a".repeat(COLUMNS)).is_ok());
    }
}
