//! The benchmark against the original tools: `benchmarks/manifest.toml` names
//! the tools, the inputs and the command of every tool for every task.
//!
//! `check` validates it against the pinned versions, `setup` installs the
//! original tools as native programs, and `try` runs every command once on a
//! small input. `measure` times them.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::atomic::{AtomicUsize, Ordering};

use anyhow::{Context, Result, bail, ensure};
use serde::Deserialize;

use crate::{data, differential, golden};

mod compare;
mod inputs;
mod measure;
mod report;

pub use inputs::prepare;
pub use measure::{Options, run};
pub use report::report;

use inputs::make_input;

/// Our own entry under `[tools]`: the release build of this repository.
const OURS: &str = "damageprofiler-rs";
/// The environment of the programs that inputs are made with.
const INPUT_ENVIRONMENT: &str = "data";
/// Commands that `try` runs at the same time.
const TRIED_AT_ONCE: usize = 4;

/// `benchmarks/manifest.toml`.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Manifest {
    settings: Settings,
    pixi: Pixi,
    tools: BTreeMap<String, Tool>,
    source: Vec<Source>,
    input: Vec<Input>,
    tasks: BTreeMap<String, Task>,
    command: Vec<Step>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Settings {
    runs: u32,
    long_minutes: u32,
    long_runs: u32,
    single_minutes: u32,
    limit_minutes: u32,
    threads: u32,
    thread_series: Vec<u32>,
}

/// The program that installs the environments.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Pixi {
    version: String,
    /// `<os>-<architecture>` as Rust names them.
    platform: String,
    url: String,
    sha256: String,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Tool {
    name: String,
    version: String,
    /// The tool in `reference-tools/manifest.toml` whose version this has to be.
    pinned_as: Option<String>,
    /// The environment of `pixi.toml` it runs in.
    environment: Option<String>,
    /// Its package there.
    package: Option<String>,
    /// Its recipe in `build.sh`.
    build: Option<String>,
    version_command: String,
    /// What `version_command` has to print.
    says: String,
}

/// An archive that a tool is built from.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Source {
    file: String,
    builds: String,
    url: String,
    sha256: String,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Input {
    id: String,
    /// The datasets it is made from; empty if it is made `from` another input.
    #[serde(default)]
    datasets: Vec<String>,
    from: Option<String>,
    description: String,
    make: Vec<String>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Task {
    title: String,
    inputs: Vec<String>,
    r#try: String,
}

/// `[[command]]`: what one tool runs for one task.
#[derive(Clone, Deserialize)]
#[serde(deny_unknown_fields)]
struct Step {
    id: String,
    task: String,
    tool: String,
    #[serde(default)]
    given: Vec<String>,
    #[serde(default)]
    prepare: Vec<String>,
    run: Vec<String>,
    outputs: Vec<String>,
    counterpart: Option<String>,
    same: Option<String>,
    /// How the outputs are compared, and how large the difference may be.
    check: Option<compare::Check>,
    #[serde(default)]
    allow: f64,
    #[serde(default)]
    differs: Vec<String>,
}

fn load(root: &Path) -> Result<Manifest> {
    let path = root.join("benchmarks/manifest.toml");
    toml::from_str(
        &fs::read_to_string(&path).with_context(|| format!("reading {}", path.display()))?,
    )
    .with_context(|| format!("parsing {}", path.display()))
}

/// What the manifest is validated against.
struct Known {
    /// Version of every tool of `reference-tools/manifest.toml`.
    pinned: BTreeMap<String, String>,
    datasets: BTreeSet<String>,
    /// The packages of each environment, as `<name>-<version>-<build>`.
    packages: BTreeMap<String, BTreeSet<String>>,
    /// `build.sh`.
    recipes: String,
}

fn known(root: &Path) -> Result<Known> {
    let environments = root.join("benchmarks/environments");
    let read = |name: &str| {
        fs::read_to_string(environments.join(name))
            .with_context(|| format!("reading benchmarks/environments/{name}"))
    };
    Ok(Known {
        pinned: golden::manifest(root)?
            .tools
            .into_iter()
            .map(|(id, tool)| (id, tool.version))
            .collect(),
        datasets: data::ids()?,
        packages: locked_packages(&read("pixi.lock")?),
        recipes: read("build.sh")?,
    })
}

/// The packages per environment of a `pixi.lock`. Its first part lists them as
///
/// ```yaml
/// environments:
///   bamutil:
///     packages:
///       osx-arm64:
///       - conda: https://…/bamutil-1.0.15-h697fd72_7.conda
/// packages:
/// ```
fn locked_packages(lock: &str) -> BTreeMap<String, BTreeSet<String>> {
    let mut packages: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    let mut environment = None;
    for line in lock
        .lines()
        .skip_while(|line| *line != "environments:")
        .skip(1)
        .take_while(|line| line.starts_with(' '))
    {
        if let Some(name) = line.strip_prefix("  ").and_then(|l| l.strip_suffix(':'))
            && !name.starts_with(' ')
        {
            environment = Some(name.to_owned());
            packages.entry(name.to_owned()).or_default();
        } else if let Some((_, url)) = line.split_once("- conda: ")
            && let Some(environment) = &environment
        {
            let file = url.rsplit('/').next().unwrap_or(url);
            let file = file
                .strip_suffix(".conda")
                .or_else(|| file.strip_suffix(".tar.bz2"))
                .unwrap_or(file);
            packages
                .entry(environment.clone())
                .or_default()
                .insert(file.to_owned());
        }
    }
    packages
}

/// Whether `packages` has this version of the package, of any build.
fn has_package(packages: &BTreeSet<String>, name: &str, version: &str) -> bool {
    let start = format!("{name}-{version}-");
    packages
        .iter()
        .any(|p| p.strip_prefix(&start).is_some_and(|b| !b.contains('-')))
}

fn is_sha256(text: &str) -> bool {
    text.len() == 64
        && text
            .bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}

/// A path below the folder it is meant for.
fn is_plain(path: &str) -> bool {
    !path.is_empty()
        && !path.starts_with('/')
        && path.split('/').all(|p| !p.is_empty() && p != "..")
}

fn validate(manifest: &Manifest, known: &Known) -> Result<()> {
    let settings = &manifest.settings;
    ensure!(
        settings.runs >= settings.long_runs && settings.long_runs > 1,
        "settings: a long command runs more than once, and at most `runs` times"
    );
    ensure!(
        0 < settings.long_minutes
            && settings.long_minutes < settings.single_minutes
            && settings.single_minutes < settings.limit_minutes,
        "settings: `long_minutes`, `single_minutes` and `limit_minutes` have to grow"
    );
    ensure!(
        settings.threads == 1,
        "settings: the headline comparison is single-threaded"
    );
    ensure!(
        settings.thread_series.first() == Some(&1)
            && settings.thread_series.windows(2).all(|w| w[0] < w[1]),
        "settings: `thread_series` starts at 1 and grows"
    );
    ensure!(
        is_sha256(&manifest.pixi.sha256) && manifest.pixi.url.contains(&manifest.pixi.version),
        "pixi: give the address of version {} and its sha256",
        manifest.pixi.version
    );
    ensure!(
        manifest.tools.contains_key(OURS),
        "there is no tool `{OURS}`"
    );
    for (id, tool) in &manifest.tools {
        validate_tool(id, tool, manifest, known)?;
    }

    let mut files = BTreeSet::new();
    for source in &manifest.source {
        let file = &source.file;
        ensure!(
            is_plain(file) && !file.contains('/') && files.insert(file),
            "source `{file}`: use a plain file name, and each once"
        );
        ensure!(
            source.url.starts_with("https://") && is_sha256(&source.sha256),
            "source `{file}` needs an https address and a sha256"
        );
        ensure!(
            manifest
                .tools
                .values()
                .any(|t| t.build.as_ref() == Some(&source.builds)),
            "source `{file}` builds `{}`, which no tool is",
            source.builds
        );
    }

    let mut inputs = BTreeMap::new();
    for input in &manifest.input {
        let id = &input.id;
        ensure!(
            inputs.insert(id.as_str(), input).is_none(),
            "input `{id}` is there twice"
        );
        ensure!(
            is_plain(id) && !id.contains('/') && !input.description.is_empty(),
            "input `{id}` needs a plain name and a description"
        );
        ensure!(
            input.datasets.is_empty() == input.from.is_some(),
            "input `{id}`: give either its datasets or the input it is made `from`"
        );
        if let Some(from) = &input.from {
            ensure!(
                from != id && inputs.contains_key(from.as_str()),
                "input `{id}` is made from `{from}`, which has to come before it"
            );
        }
        for dataset in &input.datasets {
            ensure!(
                known.datasets.contains(dataset),
                "input `{id}`: data/datasets.toml has no dataset `{dataset}`"
            );
        }
        ensure!(!input.make.is_empty(), "input `{id}`: say how to `make` it");
    }

    for (id, task) in &manifest.tasks {
        ensure!(
            !task.title.is_empty() && !task.inputs.is_empty(),
            "task {id} needs a title and inputs"
        );
        for input in &task.inputs {
            ensure!(
                inputs.contains_key(input.as_str()),
                "task {id}: there is no input `{input}`"
            );
        }
        ensure!(
            inputs.contains_key(task.r#try.as_str()),
            "task {id}: there is no input `{}`",
            task.r#try
        );
        ensure!(
            manifest
                .command
                .iter()
                .any(|c| &c.task == id && c.counterpart.is_some()),
            "task {id} compares nothing"
        );
    }
    validate_commands(manifest)
}

fn validate_tool(id: &str, tool: &Tool, manifest: &Manifest, known: &Known) -> Result<()> {
    ensure!(
        !tool.name.is_empty() && !tool.version_command.is_empty() && !tool.says.is_empty(),
        "tool `{id}` needs `name`, `version_command` and `says`"
    );
    ensure!(
        manifest.command.iter().any(|c| c.tool == id),
        "tool `{id}` has no command"
    );
    if id == OURS {
        return Ok(());
    }
    if let Some(pinned) = &tool.pinned_as {
        let version = known
            .pinned
            .get(pinned)
            .with_context(|| format!("tool `{id}`: reference-tools has no `{pinned}`"))?;
        ensure!(
            version == &tool.version,
            "tool `{id}` is version {}, but reference-tools pins {version}",
            tool.version
        );
    }
    let environment = tool
        .environment
        .as_ref()
        .with_context(|| format!("tool `{id}` has no environment"))?;
    let packages = known
        .packages
        .get(environment)
        .with_context(|| format!("tool `{id}`: pixi.lock has no environment `{environment}`"))?;
    match (&tool.package, &tool.build) {
        (Some(package), None) => ensure!(
            has_package(packages, package, &tool.version),
            "tool `{id}`: environment `{environment}` has no {package} {}",
            tool.version
        ),
        (None, Some(build)) => {
            ensure!(
                known.recipes.contains(&format!("\n{build})\n")),
                "tool `{id}`: build.sh has no recipe `{build}`"
            );
            ensure!(
                manifest.source.iter().any(|s| &s.builds == build),
                "tool `{id}`: no source for `{build}`"
            );
        }
        _ => bail!("tool `{id}`: give either `package` or `build`"),
    }
    Ok(())
}

fn validate_commands(manifest: &Manifest) -> Result<()> {
    let mut commands = BTreeMap::new();
    for command in &manifest.command {
        ensure!(
            commands.insert(command.id.as_str(), command).is_none(),
            "command `{}` is there twice",
            command.id
        );
    }
    let mut met = BTreeSet::new();
    for command in &manifest.command {
        let id = &command.id;
        ensure!(
            manifest.tasks.contains_key(&command.task),
            "command `{id}`: there is no task {}",
            command.task
        );
        ensure!(
            id.starts_with(&format!("{}-", command.task.to_lowercase())) && !id.contains('/'),
            "command `{id}`: begin the id with its task"
        );
        ensure!(
            manifest.tools.contains_key(&command.tool),
            "command `{id}`: there is no tool `{}`",
            command.tool
        );
        ensure!(
            !command.run.is_empty()
                && !command.outputs.is_empty()
                && command.outputs.iter().all(|o| is_plain(o)),
            "command `{id}` needs `run`, and `outputs` below the folder `out`"
        );
        for line in command.lines() {
            let rest = line.replace("{threads}", "");
            ensure!(
                !rest.contains("{threads") && !rest.contains("threads}"),
                "command `{id}`: `{line}` has a placeholder that is not {{threads}}"
            );
        }
        ensure!(
            command.given.iter().all(|line| !line.contains("{threads}")),
            "command `{id}`: `given` is not timed and has one thread"
        );
        if command.tool == OURS {
            ensure!(
                command.counterpart.is_none()
                    && command.same.is_none()
                    && command.check.is_none()
                    && command.differs.is_empty()
                    && command.prepare.is_empty(),
                "command `{id}`: `counterpart`, `same`, `check`, `differs` and `prepare` are for the other tools"
            );
            continue;
        }
        let counterpart = command
            .counterpart
            .as_deref()
            .with_context(|| format!("command `{id}` has no counterpart"))?;
        ensure!(
            commands
                .get(counterpart)
                .is_some_and(|c| c.tool == OURS && c.task == command.task),
            "command `{id}`: `{counterpart}` is no command of {OURS} for {}",
            command.task
        );
        ensure!(
            command.same.as_ref().is_some_and(|s| !s.is_empty()),
            "command `{id}`: say what has to be the `same`"
        );
        ensure!(
            command.check.is_some() && (0.0..1.0).contains(&command.allow),
            "command `{id}`: say how to `check` it, and what to `allow` from 0 to 1"
        );
        ensure!(
            commands[counterpart].given == command.given,
            "command `{id}` is given something else than `{counterpart}`"
        );
        met.insert(counterpart);
    }
    if let Some(id) = commands
        .values()
        .find(|c| c.tool == OURS && !met.contains(c.id.as_str()))
        .map(|c| &c.id)
    {
        bail!("command `{id}` is the counterpart of nothing");
    }
    Ok(())
}

impl Step {
    fn lines(&self) -> impl Iterator<Item = &String> {
        self.given.iter().chain(&self.prepare).chain(&self.run)
    }
}

fn with_threads(line: &str, threads: u32) -> String {
    line.replace("{threads}", &threads.to_string())
}

pub fn check() -> Result<()> {
    let root = golden::repo_root()?;
    let manifest = load(&root)?;
    validate(&manifest, &known(&root)?)?;
    println!(
        "benchmarks/manifest.toml is valid: {} tasks, {} tools, {} commands, {} inputs",
        manifest.tasks.len(),
        manifest.tools.len(),
        manifest.command.len(),
        manifest.input.len()
    );
    Ok(())
}

fn chosen<'a>(manifest: &'a Manifest, filter: Option<&str>) -> Result<Vec<&'a Step>> {
    let commands: Vec<&Step> = manifest
        .command
        .iter()
        .filter(|c| filter.is_none_or(|text| c.id.contains(text)))
        .collect();
    ensure!(!commands.is_empty(), "no command matches");
    Ok(commands)
}

pub fn list(filter: Option<&str>) -> Result<()> {
    let root = golden::repo_root()?;
    let manifest = load(&root)?;
    validate(&manifest, &known(&root)?)?;
    let commands = chosen(&manifest, filter)?;
    for (id, task) in &manifest.tasks {
        let mut first = true;
        for command in commands.iter().filter(|c| &c.task == id) {
            if first {
                println!("\n{id}  {}\n    on {}", task.title, task.inputs.join(", "));
                first = false;
            }
            let tool = &manifest.tools[&command.tool];
            println!("\n  {}  ({} {})", command.id, tool.name, tool.version);
            for (kind, lines) in [
                ("given", &command.given),
                ("prepare", &command.prepare),
                ("run", &command.run),
            ] {
                for line in lines {
                    println!("    {kind:<8} {line}");
                }
            }
            for line in &command.differs {
                println!("    differs: {line}");
            }
        }
    }
    println!("\nInputs:");
    for input in &manifest.input {
        println!("  {:<24} {}", input.id, input.description);
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// Installing
// ---------------------------------------------------------------------------

/// Where everything of the benchmark goes that is not committed.
struct Places {
    root: PathBuf,
    /// `data/cache/benchmarks`.
    cache: PathBuf,
}

impl Places {
    fn new(root: &Path) -> Self {
        Self {
            root: root.to_path_buf(),
            cache: root.join("data/cache/benchmarks"),
        }
    }

    fn pixi(&self, pixi: &Pixi) -> PathBuf {
        self.cache.join(format!("pixi-{}/pixi", pixi.version))
    }

    /// The copy of `pixi.toml` that is installed: pixi puts the environments
    /// next to it.
    fn workspace(&self) -> PathBuf {
        self.cache.join("environments/pixi.toml")
    }

    /// Named after the recipes, the archives and the packages it is built with,
    /// so that a change builds anew.
    fn built(&self, build: &str, manifest: &Manifest) -> Result<PathBuf> {
        let known = known(&self.root)?;
        let mut identity = known.recipes;
        for tool in manifest.tools.values() {
            if tool.build.as_deref() == Some(build)
                && let Some(packages) = tool
                    .environment
                    .as_ref()
                    .and_then(|e| known.packages.get(e))
            {
                identity.extend(packages.iter().map(String::as_str));
            }
        }
        for source in manifest.source.iter().filter(|s| s.builds == build) {
            identity += &source.sha256;
        }
        Ok(self.cache.join(format!(
            "built/{build}-{}",
            &digest(identity.as_bytes())[..12]
        )))
    }
}

fn digest(bytes: &[u8]) -> String {
    use sha2::Digest as _;
    golden::hex(&sha2::Sha256::digest(bytes))
}

/// Downloads a file unless it is there, and verifies it either way.
fn download(url: &str, sha256: &str, target: &Path) -> Result<()> {
    if !target.exists() {
        let part = target.with_extension("part");
        println!("downloading {url}");
        let status = Command::new("curl")
            .args(["--fail", "--location", "--silent", "--show-error"])
            .args(["--retry", "5", "--retry-all-errors", "--output"])
            .arg(&part)
            .arg(url)
            .status()
            .context("running curl")?;
        ensure!(status.success(), "downloading {url} failed");
        fs::rename(&part, target)?;
    }
    let found = differential::sha256(target)?;
    ensure!(
        found == sha256,
        "{} has sha256 {found}, expected {sha256}; remove it to download it again",
        target.display()
    );
    Ok(())
}

/// Runs a command and shows its output only if it fails.
fn quietly(command: &mut Command, what: &str) -> Result<Output> {
    let output = command
        .output()
        .with_context(|| format!("starting {what}"))?;
    ensure!(
        output.status.success(),
        "{what} failed ({}):\n{}{}",
        output.status,
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    Ok(output)
}

fn pixi_command(places: &Places, manifest: &Manifest) -> Command {
    let mut command = Command::new(places.pixi(&manifest.pixi));
    command
        .env("PIXI_HOME", places.cache.join("pixi-home"))
        .env("PIXI_CACHE_DIR", places.cache.join("pixi-cache"));
    command
}

/// Installs pixi, the environments and the tools that are built.
fn install(places: &Places, manifest: &Manifest) -> Result<()> {
    let platform = format!("{}-{}", std::env::consts::OS, std::env::consts::ARCH);
    ensure!(
        platform == manifest.pixi.platform,
        "the benchmark runs on {}, and this is {platform} (OP-14 in PLAN.md)",
        manifest.pixi.platform
    );
    let program = places.pixi(&manifest.pixi);
    let folder = program.parent().context("pixi has no folder")?;
    fs::create_dir_all(folder)?;
    let archive = folder.join("pixi.tar.gz");
    download(&manifest.pixi.url, &manifest.pixi.sha256, &archive)?;
    if !program.exists() {
        quietly(
            Command::new("tar")
                .arg("-xzf")
                .arg(&archive)
                .arg("-C")
                .arg(folder),
            "unpacking pixi",
        )?;
    }

    let workspace = places.workspace();
    let folder = workspace
        .parent()
        .context("no folder for the environments")?;
    fs::create_dir_all(folder)?;
    for name in ["pixi.toml", "pixi.lock"] {
        fs::copy(
            places.root.join("benchmarks/environments").join(name),
            folder.join(name),
        )?;
    }
    println!("installing the environments");
    quietly(
        pixi_command(places, manifest)
            .args(["install", "--all", "--locked", "--manifest-path"])
            .arg(&workspace),
        "pixi install",
    )?;

    let sources = places.cache.join("sources");
    fs::create_dir_all(&sources)?;
    for source in &manifest.source {
        download(&source.url, &source.sha256, &sources.join(&source.file))?;
    }
    for (id, tool) in &manifest.tools {
        let (Some(build), Some(environment)) = (&tool.build, &tool.environment) else {
            continue;
        };
        let target = places.built(build, manifest)?;
        if target.join("done").exists() {
            continue;
        }
        println!("building {id}");
        if target.exists() {
            // Left behind by a build that failed.
            fs::remove_dir_all(&target)?;
        }
        fs::create_dir_all(&target)?;
        // The recipes need cargo and the tools of the system.
        let mut command = Command::new("bash");
        command
            .arg(places.root.join("benchmarks/environments/build.sh"))
            .args([Path::new(build), &sources, &target])
            .current_dir(&places.root);
        let variables = activation(places, manifest, environment)?;
        let path = variables.get("PATH").cloned().unwrap_or_default();
        command.envs(variables).env(
            "PATH",
            format!("{path}:{}", std::env::var("PATH").unwrap_or_default()),
        );
        quietly(&mut command, &format!("building {id}"))?;
        fs::write(target.join("done"), "")?;
    }
    Ok(())
}

/// The variables that activating an environment sets. `PATH` holds the folders
/// of the environment alone, without those of the machine.
fn activation(
    places: &Places,
    manifest: &Manifest,
    environment: &str,
) -> Result<BTreeMap<String, String>> {
    #[derive(Deserialize)]
    struct Hook {
        environment_variables: BTreeMap<String, String>,
    }
    let output = quietly(
        pixi_command(places, manifest)
            .args([
                "shell-hook",
                "--json",
                "--locked",
                "--environment",
                environment,
            ])
            .arg("--manifest-path")
            .arg(places.workspace()),
        "pixi shell-hook",
    )
    .context("run `cargo xtask bench setup` first")?;
    let hook: Hook = serde_json::from_slice(&output.stdout).context("reading pixi shell-hook")?;
    let folder = places.cache.join("environments");
    let mut variables = hook.environment_variables;
    variables.retain(|name, _| !name.starts_with("PIXI_"));
    if let Some(path) = variables.get_mut("PATH") {
        *path = path
            .split(':')
            .filter(|p| Path::new(p).starts_with(&folder))
            .collect::<Vec<_>>()
            .join(":");
    }
    Ok(variables)
}

/// The environments the commands run in: nothing of the caller's own is in them.
struct Programs {
    variables: BTreeMap<String, BTreeMap<String, String>>,
}

impl Programs {
    fn new(places: &Places, manifest: &Manifest) -> Result<Self> {
        let home = places.cache.join("home");
        fs::create_dir_all(&home)?;
        let mut variables = BTreeMap::new();
        for (id, tool) in &manifest.tools {
            let mut own = match &tool.environment {
                Some(environment) => activation(places, manifest, environment)?,
                None => BTreeMap::new(),
            };
            let mut path = Vec::new();
            if let Some(build) = &tool.build {
                path.push(
                    places
                        .built(build, manifest)?
                        .join("bin")
                        .display()
                        .to_string(),
                );
            }
            path.extend(own.get("PATH").filter(|p| !p.is_empty()).cloned());
            path.push(places.root.join("target/release").display().to_string());
            path.push("/usr/bin:/bin:/usr/sbin:/sbin".to_owned());
            own.insert("PATH".to_owned(), path.join(":"));
            own.insert("HOME".to_owned(), home.display().to_string());
            own.insert("LC_ALL".to_owned(), "C".to_owned());
            own.insert(
                "TMPDIR".to_owned(),
                std::env::temp_dir().display().to_string(),
            );
            variables.insert(id.clone(), own);
        }
        let mut data = activation(places, manifest, INPUT_ENVIRONMENT)?;
        let path = data.get("PATH").cloned().unwrap_or_default();
        for (name, value) in [
            ("PATH", format!("{path}:/usr/bin:/bin:/usr/sbin:/sbin")),
            ("HOME", home.display().to_string()),
            ("TMPDIR", std::env::temp_dir().display().to_string()),
            (
                "DATA",
                places
                    .root
                    .join("data/cache/datasets")
                    .display()
                    .to_string(),
            ),
            ("SHARED", places.cache.join("genomes").display().to_string()),
            (
                "PREPARE",
                places
                    .root
                    .join("benchmarks/prepare.sh")
                    .display()
                    .to_string(),
            ),
        ] {
            data.insert(name.to_owned(), value);
        }
        ensure!(
            variables
                .insert(INPUT_ENVIRONMENT.to_owned(), data)
                .is_none(),
            "no tool can be named `{INPUT_ENVIRONMENT}`"
        );
        Ok(Self { variables })
    }

    /// One line of the manifest for `bash`.
    fn shell(&self, tool: &str, line: &str, folder: &Path) -> Command {
        let mut command = Command::new("/bin/bash");
        command
            .args(["-euo", "pipefail", "-c", line])
            .current_dir(folder)
            .env_clear()
            .envs(&self.variables[tool]);
        command
    }

    /// Every tool has to say the version the manifest gives.
    fn check_versions(&self, manifest: &Manifest, folder: &Path) -> Result<()> {
        for (id, tool) in &manifest.tools {
            // Some print it with their usage, and fail.
            let output = self.shell(id, &tool.version_command, folder).output()?;
            let text = [output.stdout, output.stderr].concat();
            let text = String::from_utf8_lossy(&text);
            ensure!(
                text.contains(&tool.says),
                "{id}: `{}` does not say `{}`, but:\n{text}",
                tool.version_command,
                tool.says
            );
            println!("  {:<22} {}", id, tool.version);
        }
        Ok(())
    }
}

fn build_ours(root: &Path) -> Result<()> {
    let status = Command::new("cargo")
        .args(["build", "--release", "--locked", "--quiet"])
        .args(["--package", "damageprofiler-rs"])
        .current_dir(root)
        .status()?;
    ensure!(status.success(), "building damageprofiler-rs failed");
    Ok(())
}

/// Everything installed, and the environments of the tools.
fn ready(root: &Path, manifest: &Manifest) -> Result<(Places, Programs)> {
    validate(manifest, &known(root)?)?;
    let places = Places::new(root);
    install(&places, manifest)?;
    build_ours(root)?;
    let programs = Programs::new(&places, manifest)?;
    programs.check_versions(manifest, &places.cache)?;
    Ok((places, programs))
}

pub fn setup() -> Result<()> {
    let root = golden::repo_root()?;
    let manifest = load(&root)?;
    ready(&root, &manifest)?;
    println!("every tool is there in the version of the manifest");
    Ok(())
}

// ---------------------------------------------------------------------------
// Trying
// ---------------------------------------------------------------------------

/// An output that is there and not empty: a file, or a folder with files.
fn is_written(path: &Path) -> bool {
    if path.is_dir() {
        fs::read_dir(path).is_ok_and(|mut entries| entries.next().is_some())
    } else {
        fs::metadata(path).is_ok_and(|m| m.len() > 0)
    }
}

/// Runs one command in a new folder. Returns what is wrong, if anything.
fn try_one(
    command: &Step,
    programs: &Programs,
    input: &Path,
    folder: &Path,
    threads: u32,
) -> Result<Option<String>> {
    make_folder(input, folder)?;
    for (number, line) in command.lines().enumerate() {
        let line = with_threads(line, threads);
        let output = programs.shell(&command.tool, &line, folder).output()?;
        fs::write(folder.join(format!("{number}.stdout")), &output.stdout)?;
        fs::write(folder.join(format!("{number}.stderr")), &output.stderr)?;
        if !output.status.success() {
            let text = String::from_utf8_lossy(&output.stderr);
            let end: Vec<&str> = text.lines().rev().take(5).collect();
            return Ok(Some(format!(
                "`{line}` ended with {}: {}",
                output.status,
                end.into_iter().rev().collect::<Vec<_>>().join("\n    ")
            )));
        }
    }
    Ok(missing_outputs(command, folder))
}

/// A new folder for a command, with the input and an empty `out`.
fn make_folder(input: &Path, folder: &Path) -> Result<()> {
    if folder.exists() {
        fs::remove_dir_all(folder)?;
    }
    fs::create_dir_all(folder.join("out"))?;
    for name in ["reads.bam", "reference.fa", "reference.fa.fai"] {
        differential::link(&input.join(name), &folder.join(name))?;
    }
    Ok(())
}

/// What is wrong with the outputs of a command, if anything.
fn missing_outputs(command: &Step, folder: &Path) -> Option<String> {
    let missing: Vec<&str> = command
        .outputs
        .iter()
        .filter(|o| !is_written(&folder.join("out").join(o)))
        .map(String::as_str)
        .collect();
    (!missing.is_empty()).then(|| format!("did not write {}", missing.join(", ")))
}

pub fn try_all(filter: Option<&str>, input: Option<&str>, write_record: bool) -> Result<()> {
    let root = golden::repo_root()?;
    let manifest = load(&root)?;
    let commands = chosen(&manifest, filter)?;
    let (places, programs) = ready(&root, &manifest)?;
    // Made one after another, before the commands that share them.
    let mut inputs = BTreeMap::new();
    for command in &commands {
        let id = input.unwrap_or(&manifest.tasks[&command.task].r#try);
        if !inputs.contains_key(id) {
            inputs.insert(id, make_input(&places, &programs, &manifest, id)?);
        }
    }
    // Nothing is timed, so several can run at once.
    let next = AtomicUsize::new(0);
    let failed = std::thread::scope(|scope| -> Result<usize> {
        let workers: Vec<_> = (0..TRIED_AT_ONCE)
            .map(|_| {
                scope.spawn(|| -> Result<usize> {
                    let mut failed = 0;
                    while let Some(command) = commands.get(next.fetch_add(1, Ordering::Relaxed)) {
                        let id = input.unwrap_or(&manifest.tasks[&command.task].r#try);
                        let folder = root.join("benchmarks/work/try").join(&command.id);
                        let threads = manifest.settings.threads;
                        match try_one(command, &programs, &inputs[id], &folder, threads)? {
                            None => println!("ok      {}", command.id),
                            Some(problem) => {
                                failed += 1;
                                println!("FAILED  {}: {problem}", command.id);
                            }
                        }
                    }
                    Ok(failed)
                })
            })
            .collect();
        let mut failed = 0;
        for worker in workers {
            failed += worker
                .join()
                .map_err(|_| anyhow::anyhow!("a trial panicked"))??;
        }
        Ok(failed)
    })?;
    ensure!(
        failed == 0,
        "{failed} of {} commands failed; their output is in benchmarks/work/try",
        commands.len()
    );
    println!("{} commands ran and wrote what they should", commands.len());
    let mut comparisons = Vec::new();
    for command in &commands {
        let Some(ours) = &command.counterpart else {
            continue;
        };
        if commands.iter().any(|c| &c.id == ours) {
            let work = root.join("benchmarks/work/try");
            let found = compare::compare(
                &programs,
                command,
                (&work.join(&command.id), &work.join(ours)),
                input.unwrap_or(&manifest.tasks[&command.task].r#try),
                manifest.settings.threads,
            )?;
            println!("{}", found.line());
            comparisons.push(found);
        }
    }
    // With the few reads of a small input, two models can be far apart.
    let differ = comparisons
        .iter()
        .filter(|c| c.allowed == 0.0 && !c.passes())
        .count();
    ensure!(
        differ == 0,
        "{differ} outputs that have to be the same are not"
    );
    if write_record {
        fs::write(
            root.join("benchmarks/trial.md"),
            record(&manifest, &comparisons, &golden::utc_now()?),
        )?;
        println!("wrote benchmarks/trial.md");
    }
    Ok(())
}

/// The record of a trial in which every command passed.
fn record(manifest: &Manifest, comparisons: &[compare::Comparison], date: &str) -> String {
    let mut text = format!(
        "# Trial of the benchmark commands\n\n\
         Written by `cargo xtask bench try --record` on {}. Every command of \
         [manifest.toml](manifest.toml) ran once on its small input, as a native program on {}, \
         ended without an error and wrote the files the manifest names. This shows that the \
         commands work. It is not a measurement.\n\n\
         | Tool | Version | Installed from |\n| --- | --- | --- |\n",
        date.split('T').next().unwrap_or(date),
        manifest.pixi.platform
    );
    for tool in manifest.tools.values() {
        let from = match (&tool.package, &tool.build) {
            (Some(package), _) => format!(
                "package `{package}`, environment `{}`",
                tool.environment.as_deref().unwrap_or_default()
            ),
            (None, Some(_)) => "source".to_owned(),
            (None, None) => "source, release build".to_owned(),
        };
        let _ = writeln!(text, "| {} | {} | {from} |", tool.name, tool.version);
    }
    text += "\n| Task | Command | Tool | Input |\n| --- | --- | --- | --- |\n";
    for command in &manifest.command {
        let tool = &manifest.tools[&command.tool];
        let version = if command.tool == OURS {
            String::new()
        } else {
            format!(" {}", tool.version)
        };
        let _ = writeln!(
            text,
            "| {} | `{}` | {}{version} | `{}` |",
            command.task, command.id, tool.name, manifest.tasks[&command.task].r#try
        );
    }
    text += "\n## Outputs compared\n\n\
        Each original against its counterpart. Models are far apart on so few reads; the \
        comparisons on the timed inputs are in the report.\n\n\
        | Command | Counterpart | Has to be the same | Found |\n| --- | --- | --- | --- |\n";
    for found in comparisons {
        let command = manifest.command.iter().find(|c| c.id == found.command);
        if let Some(command) = command
            && let (Some(ours), Some(same)) = (&command.counterpart, &command.same)
        {
            let _ = writeln!(
                text,
                "| `{}` | `{ours}` | {same} | {} |",
                found.command, found.detail
            );
        }
    }
    text
}

#[cfg(test)]
mod tests {
    use super::*;

    fn real() -> (Manifest, Known) {
        let root = golden::repo_root().unwrap();
        (load(&root).unwrap(), known(&root).unwrap())
    }

    /// The message for the manifest after a change.
    fn problem(change: impl FnOnce(&mut Manifest)) -> String {
        let (mut manifest, known) = real();
        change(&mut manifest);
        validate(&manifest, &known).unwrap_err().to_string()
    }

    fn command<'a>(manifest: &'a mut Manifest, id: &str) -> &'a mut Step {
        manifest.command.iter_mut().find(|c| c.id == id).unwrap()
    }

    #[test]
    fn the_manifest_is_valid() {
        let (manifest, known) = real();
        validate(&manifest, &known).unwrap();
    }

    /// PLAN.md, section 11: the tools of every task.
    #[test]
    fn every_task_has_the_tools_of_the_plan() {
        let (manifest, _) = real();
        let plan: [(&str, &[&str]); 7] = [
            (
                "T1",
                &[
                    "bam2prof",
                    "damageprofiler",
                    "damageprofiler-0.4.9",
                    "mapdamage",
                    "metadmg",
                    "pmdshodh",
                    "pmdtools",
                ],
            ),
            ("T2", &["damageprofiler", "mapdamage"]),
            (
                "T3",
                &[
                    "bam2prof",
                    "damageprofiler",
                    "mapdamage",
                    "metadmg",
                    "pydamage",
                ],
            ),
            ("T4", &["mapdamage", "metadmg", "ngsbriggs", "pydamage"]),
            ("T5", &["mapdamage"]),
            ("T6", &["metadmg", "pmdshodh", "pmdtools"]),
            ("T7", &["bamutil", "pmd-mask"]),
        ];
        assert_eq!(manifest.tasks.len(), plan.len());
        for (task, tools) in plan {
            let found: BTreeSet<&str> = manifest
                .command
                .iter()
                .filter(|c| c.task == task && c.tool != OURS)
                .map(|c| c.tool.as_str())
                .collect();
            assert_eq!(found, tools.iter().copied().collect(), "{task}");
        }
    }

    #[test]
    fn a_version_has_to_be_the_pinned_one() {
        let text = problem(|m| m.tools.get_mut("mapdamage").unwrap().version = "2.2.2".into());
        assert!(text.contains("reference-tools pins 2.2.3"), "{text}");
        let text = problem(|m| {
            let tool = m.tools.get_mut("damageprofiler-0.4.9").unwrap();
            tool.version = "0.4".into();
        });
        assert!(text.contains("has no damageprofiler 0.4"), "{text}");
        let text = problem(|m| m.tools.get_mut("ngsbriggs").unwrap().build = Some("other".into()));
        assert!(text.contains("no recipe `other`"), "{text}");
    }

    #[test]
    fn commands_have_to_fit_together() {
        let text = problem(|m| command(m, "t1-mapdamage").counterpart = Some("t2-legacy".into()));
        assert!(
            text.contains("no command of damageprofiler-rs for T1"),
            "{text}"
        );
        let text = problem(|m| command(m, "t1-mapdamage").counterpart = None);
        assert!(text.contains("has no counterpart"), "{text}");
        let text = problem(|m| command(m, "t1-mapdamage").same = None);
        assert!(text.contains("the `same`"), "{text}");
        let text = problem(|m| command(m, "t1-mapdamage").check = None);
        assert!(text.contains("how to `check`"), "{text}");
        let text = problem(|m| command(m, "t1-mapdamage").allow = 1.0);
        assert!(text.contains("what to `allow`"), "{text}");
        let text = problem(|m| command(m, "t1-mapdamage").counterpart = Some("t1-legacy".into()));
        assert!(text.contains("counterpart of nothing"), "{text}");
        let text = problem(|m| command(m, "t5-rescale-only").given.clear());
        assert!(text.contains("is given something else"), "{text}");
        let text = problem(|m| command(m, "t1-legacy").prepare.push("true".into()));
        assert!(text.contains("are for the other tools"), "{text}");
        let text = problem(|m| command(m, "t1-legacy").outputs = vec!["../x".into()]);
        assert!(text.contains("below the folder `out`"), "{text}");
        let text = problem(|m| command(m, "t1-legacy").run = vec!["x {threads".into()]);
        assert!(text.contains("placeholder"), "{text}");
        let text = problem(|m| command(m, "t1-mapdamage").id = "t2-mapdamage".into());
        assert!(text.contains("twice"), "{text}");
    }

    #[test]
    fn inputs_and_tasks_have_to_be_there() {
        let text = problem(|m| m.input[0].datasets.push("nothing".into()));
        assert!(text.contains("no dataset `nothing`"), "{text}");
        let text = problem(|m| m.input[0].from = Some("x".into()));
        assert!(text.contains("either its datasets"), "{text}");
        let text = problem(|m| {
            m.input[0].datasets.clear();
            m.input[0].from = Some("tu7".into());
        });
        assert!(text.contains("before it"), "{text}");
        let text = problem(|m| m.input[0].make.clear());
        assert!(text.contains("how to `make` it"), "{text}");
        let text = problem(|m| m.tasks.get_mut("T3").unwrap().r#try = "x".into());
        assert!(text.contains("no input `x`"), "{text}");
        let text = problem(|m| m.tasks.get_mut("T3").unwrap().inputs.push("x".into()));
        assert!(text.contains("no input `x`"), "{text}");
        let text = problem(|m| m.settings.threads = 2);
        assert!(text.contains("single-threaded"), "{text}");
        let text = problem(|m| m.source[0].sha256.truncate(10));
        assert!(text.contains("sha256"), "{text}");
    }

    #[test]
    fn a_lock_file_is_read() {
        let lock = "version: 7\nplatforms:\n- name: osx-arm64\nenvironments:\n  a:\n    channels:\n    \
                    - url: https://x/\n    packages:\n      osx-arm64:\n      \
                    - conda: https://x/noarch/tool-1.1-0.tar.bz2\n      \
                    - conda: https://x/noarch/tool-extra-1.0-h1_2.conda\n  b:\n    packages: {}\n\
                    packages:\n- conda: https://x/noarch/other-2.0-0.conda\n";
        let packages = locked_packages(lock);
        assert_eq!(packages.keys().collect::<Vec<_>>(), ["a", "b"]);
        assert_eq!(packages["a"].len(), 2);
        assert!(packages["b"].is_empty());
        assert!(has_package(&packages["a"], "tool", "1.1"));
        assert!(has_package(&packages["a"], "tool-extra", "1.0"));
        assert!(!has_package(&packages["a"], "tool", "1.0"));
        assert!(!has_package(&packages["a"], "tool", "1"));
        // `tool` of version `extra` and build `1.0-h1_2`: a build has no hyphen.
        assert!(!has_package(&packages["a"], "tool", "extra"));
    }

    #[test]
    fn a_command_is_tried_in_a_clean_environment() {
        let folder = std::env::temp_dir().join(format!("xtask-bench-{}", std::process::id()));
        let input = folder.join("input");
        fs::create_dir_all(&input).unwrap();
        for name in ["reads.bam", "reference.fa", "reference.fa.fai"] {
            fs::write(input.join(name), name).unwrap();
        }
        let programs = Programs {
            variables: BTreeMap::from([(
                "x".to_owned(),
                BTreeMap::from([("PATH".to_owned(), "/usr/bin:/bin".to_owned())]),
            )]),
        };
        let step = |run: &str| Step {
            id: "t1-x".into(),
            task: "T1".into(),
            tool: "x".into(),
            given: vec!["cat reference.fa.fai > given.txt".into()],
            prepare: vec![],
            run: vec![run.into()],
            outputs: vec!["a".into()],
            counterpart: None,
            same: None,
            check: None,
            allow: 0.0,
            differs: vec![],
        };
        let run =
            |line: &str| try_one(&step(line), &programs, &input, &folder.join("work"), 3).unwrap();
        assert_eq!(
            run("cat reads.bam given.txt > out/a; [ {threads} = 3 ]"),
            None
        );
        assert_eq!(run("[ -z \"${CARGO:-}${USER:-}\" ]; echo x > out/a"), None);
        assert_eq!(run("true"), Some("did not write a".into()));
        assert_eq!(run(": > out/a"), Some("did not write a".into()));
        assert!(
            run("false | cat > out/a; echo x > out/a")
                .unwrap()
                .contains("ended with")
        );
        assert!(run("echo why >&2; exit 4").unwrap().contains("4: why"));
        fs::remove_dir_all(&folder).unwrap();
    }
}
