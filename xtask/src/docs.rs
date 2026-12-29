//! Writes the command reference, `docs/commands`, from what the program prints.
//!
//! Each page has the options of one command as tables, made from its `--help`,
//! and a picture of what `-h` shows in a terminal of 100 columns, in the
//! program's own colours. A word of the help that is on no table is an error, so
//! a form that the reader here does not know cannot get lost unseen.
//!
//! The pages of the JSON files, `docs/json`, are made from their schemas. A key
//! without a description is an error.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::process::{Command, Stdio};

use anyhow::{Context, Result, bail, ensure};
use serde_json::{Map, Value};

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

/// The JSON files: the page, the file, the beginning of the names of its schemas, and
/// what comes before the tables.
const JSON: [(&str, &str, &str, &str); 2] = [
    (
        "summary",
        "damageprofiler-rs.json",
        "damageprofiler-rs-",
        "The summary file that [`profile`](../commands/profile.md) writes and that `report`, `fit` and `trim --profile` read. A program that reads it needs no other file. [Output of profile](../profile-output.md#damageprofiler-rsjson) explains the terms and lists the changes from version to version.",
    ),
    (
        "fit",
        "fit.json",
        "fit-",
        "What [`fit`](../commands/fit.md) writes, with the numbers of all its tables. [Output of fit](../fit-output.md) explains the terms.",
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

/// A node of a schema with what it refers to put in; its own keys win, and
/// the properties of both are kept.
fn resolved(schema: &Value, node: &Value) -> Result<Map<String, Value>> {
    let mut own = node.as_object().context("not an object")?.clone();
    let Some(Value::String(address)) = own.remove("$ref") else {
        return Ok(own);
    };
    let pointer = address.strip_prefix('#').context("a reference elsewhere")?;
    let target = schema.pointer(pointer).context("a reference to nothing")?;
    let mut all = resolved(schema, target)?;
    for (key, value) in own {
        match (all.get_mut(&key), value) {
            (Some(Value::Object(old)), Value::Object(new)) if key == "properties" => {
                old.extend(new);
            }
            (_, value) => {
                all.insert(key, value);
            }
        }
    }
    Ok(all)
}

/// The node without the `null` that it may be as well, and whether it may.
fn without_null(schema: &Value, node: Map<String, Value>) -> Result<(Map<String, Value>, bool)> {
    let Some(choices) = node.get("oneOf").and_then(Value::as_array) else {
        let null = node
            .get("type")
            .and_then(Value::as_array)
            .is_some_and(|types| types.iter().any(|kind| kind == "null"));
        return Ok((node, null));
    };
    let real: Vec<&Value> = choices
        .iter()
        .filter(|choice| choice["type"] != "null")
        .collect();
    ensure!(
        real.len() == 1 && choices.len() == 2,
        "a choice of more than a value and null"
    );
    Ok((resolved(schema, real[0])?, true))
}

/// What kind of value a node is, in words.
fn kind(schema: &Value, node: &Map<String, Value>, null: bool) -> Result<String> {
    let literal = |value: &Value| match value {
        Value::Null => "null".to_owned(),
        value => format!("`{value}`"),
    };
    let mut kind = if let Some(value) = node.get("const") {
        literal(value)
    } else if let Some(values) = node.get("enum").and_then(Value::as_array) {
        let values: Vec<String> = values.iter().map(literal).collect();
        return Ok(values.join(", "));
    } else {
        let name = match node.get("type").context("no type")? {
            Value::String(name) => name.clone(),
            Value::Array(names) => names
                .iter()
                .filter_map(Value::as_str)
                .filter(|name| *name != "null")
                .collect::<Vec<_>>()
                .join(" or "),
            _ => bail!("a type that is no name"),
        };
        match (name.as_str(), node.get("items")) {
            ("array", Some(items)) => {
                let items = resolved(schema, items)?;
                if items.contains_key("prefixItems") {
                    "array of pairs".to_owned()
                } else if items.contains_key("enum") {
                    format!("array of {}", self::kind(schema, &items, false)?)
                } else {
                    let of = without_null(schema, items)?;
                    format!("array of {}s", self::kind(schema, &of.0, false)?)
                        + if of.1 { " or null" } else { "" }
                }
            }
            _ => name,
        }
    };
    if null {
        kind.push_str(" or null");
    }
    Ok(kind)
}

/// Adds a row for every key of a node. Keys in a row that say the same
/// share one.
fn keys(schema: &Value, node: &Map<String, Value>, before: &str, rows: &mut String) -> Result<()> {
    let Some(Value::Object(properties)) = node.get("properties") else {
        return Ok(());
    };
    let mut groups: Vec<(Vec<&str>, &Value)> = Vec::new();
    for (name, value) in properties {
        match groups.last_mut() {
            Some((names, same)) if *same == value => names.push(name),
            _ => groups.push((vec![name], value)),
        }
    }
    let mut shared: (Option<&str>, Vec<String>) = (None, Vec::new());
    for (at, (names, value)) in groups.iter().enumerate() {
        let name = match names.as_slice() {
            [name] => (*name).to_owned(),
            names => format!("{{{}}}", names.join(",")),
        };
        let path = format!("{before}{name}");
        let property = resolved(schema, value)?;
        let description = property
            .get("description")
            .and_then(Value::as_str)
            .map(str::to_owned);
        let (inner, null) = without_null(schema, property)?;
        let kind = kind(schema, &inner, null).with_context(|| path.clone())?;
        let mut below = String::new();
        keys(schema, &inner, &format!("{path}."), &mut below)?;
        if let Some(items) = inner.get("items").filter(|items| items.is_object()) {
            keys(
                schema,
                &resolved(schema, items)?,
                &format!("{path}[]."),
                &mut below,
            )?;
        }
        if let Some(other) = inner.get("additionalProperties").filter(|o| o.is_object()) {
            let other = resolved(schema, other)?;
            keys(schema, &other, &format!("{path}.<name>."), &mut below)?;
        }
        if let Some(text) = description {
            let _ = writeln!(rows, "| `{path}` | {kind} | {} |", cell(&text));
        } else {
            ensure!(!below.is_empty(), "{path} has no description");
        }
        // Neighbours that refer to the same definition have the same keys
        // below them, which come once, after the last of them.
        let definition = value.get("$ref").and_then(Value::as_str);
        if definition.is_none() || definition != shared.0 {
            shared = (definition, Vec::new());
        }
        shared.1.push(name);
        let next = groups.get(at + 1).and_then(|(_, next)| next.get("$ref"));
        if definition.is_some() && next.and_then(Value::as_str) == definition {
            continue;
        }
        if shared.1.len() > 1 {
            let names = format!("{before}{{{}}}.", shared.1.join(","));
            below = below.replace(&format!("| `{path}."), &format!("| `{names}"));
        }
        rows.push_str(&below);
    }
    Ok(())
}

/// The page of a JSON file, from its schema.
fn json_page(schema: &Value, file: &str, schema_file: &str, about: &str) -> Result<String> {
    const HEAD: &str = "| Key | Value | Meaning |\n| --- | --- | --- |\n";
    let version = schema["properties"]["format_version"]["const"]
        .as_str()
        .context("a schema without a version")?;
    let mut page = format!(
        "{}# `{file}`\n\n{about}\n\nThis page is made from the JSON Schema of format {version}, [`schema/{schema_file}`](../../schema/{schema_file}). A name in `{{}}` stands for each of its parts, `[]` for each entry of an array.\n",
        MADE.replace(
            "the program's help. Change the help",
            "a schema. Change the schema"
        )
    );
    let top = schema["properties"].as_object().context("no keys")?;
    let mut rows = String::new();
    let mut sections = String::new();
    for (name, value) in top {
        let node = resolved(schema, value)?;
        let mut inside = String::new();
        let item = if let Some(items) = node.get("items") {
            keys(schema, &resolved(schema, items)?, "", &mut inside)?;
            format!("{name}[]")
        } else {
            keys(schema, &node, "", &mut inside)?;
            name.clone()
        };
        let description = node["description"].as_str().context("no description")?;
        let (inner, null) = without_null(schema, node.clone())?;
        let kind = kind(schema, &inner, null)?;
        let _ = writeln!(rows, "| `{name}` | {kind} | {} |", cell(description));
        if !inside.is_empty() {
            let _ = write!(sections, "\n## In `{item}`\n\n{HEAD}{inside}");
        }
    }
    let _ = write!(page, "\n## The whole file\n\n{HEAD}{rows}{sections}");
    Ok(page)
}

/// The newest schema whose name begins like this: its name and its text.
fn newest_schema(root: &Path, begin: &str) -> Result<(String, Value)> {
    let mut found: Option<((u32, u32), String)> = None;
    for entry in fs::read_dir(root.join("schema"))? {
        let name = entry?.file_name().to_string_lossy().into_owned();
        let Some(version) = name
            .strip_prefix(begin)
            .and_then(|rest| rest.strip_suffix(".schema.json"))
        else {
            continue;
        };
        let (first, second) = version.split_once('.').context("not a version")?;
        let version = (first.parse()?, second.parse()?);
        if found.as_ref().is_none_or(|(newest, _)| *newest < version) {
            found = Some((version, name));
        }
    }
    let (_, name) = found.with_context(|| format!("no schema {begin}"))?;
    let text = fs::read_to_string(root.join("schema").join(&name))?;
    Ok((name, serde_json::from_str(&text)?))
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
    for (page, file, begin, about) in JSON {
        let (name, schema) = newest_schema(root, begin)?;
        let text = json_page(&schema, file, &name, about).with_context(|| name.clone())?;
        files.insert(format!("docs/json/{page}.md"), text);
    }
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

    fn schema(leaf: &str) -> Value {
        let text = format!(
            r##"{{"properties": {{
                "format_version": {{"const": "1.2", "description": "V"}},
                "list": {{"type": "array", "description": "L", "items": {{"$ref": "#/$defs/item"}}}}}},
              "$defs": {{
                "n": {{"type": "integer"}},
                "item": {{"type": "object", "properties": {{
                  "A": {{"$ref": "#/$defs/n", "description": "Bases"}},
                  "C": {{"$ref": "#/$defs/n", "description": "Bases"}},
                  "z": {{"description": "Z", "oneOf": [{{"type": "object", "properties": {{"y": {leaf}}}}}, {{"type": "null"}}]}}}}}}}}}}"##
        );
        serde_json::from_str(&text).unwrap()
    }

    #[test]
    fn every_key_of_a_schema_has_a_row() {
        let schema = schema(r#"{"type": ["number", "null"], "description": "Y"}"#);
        let page = json_page(&schema, "x.json", "x-1.2.schema.json", "About.").unwrap();
        for row in [
            "| `format_version` | `\"1.2\"` | V |",
            "| `list` | array of objects | L |",
            "## In `list[]`",
            "| `{A,C}` | integer | Bases |",
            "| `z` | object or null | Z |",
            "| `z.y` | number or null | Y |",
        ] {
            assert!(page.contains(row), "{row}\n{page}");
        }
    }

    #[test]
    fn a_key_without_a_description_is_an_error() {
        let schema = schema(r#"{"type": "number"}"#);
        let error = json_page(&schema, "x.json", "x", "About.").unwrap_err();
        assert!(error.to_string().contains("z.y has no description"));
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
