//! Test and benchmark data: `data/datasets.toml` names every dataset, where it
//! comes from and how a download is verified. Nothing is committed as data;
//! `fetch` downloads into `data/cache/datasets/<id>/` and checks each file.

use std::collections::BTreeSet;
use std::fs::{self, File};
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;

use anyhow::{Context, Result, bail, ensure};
use md5::Md5;
use serde::Deserialize;
use sha2::{Digest, Sha256};

/// `data/datasets.toml`.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Manifest {
    dataset: Vec<Dataset>,
    /// How raw reads become a mapped file; carried out in M7-03.
    preparation: std::collections::BTreeMap<String, Described>,
    /// Simulated data and data derived from the datasets above.
    derived: Vec<Derived>,
    /// Parts of the test matrix that have no dataset yet.
    open: Vec<Open>,
}

/// One downloadable dataset.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
#[allow(
    dead_code,
    reason = "descriptive fields are read by people and by the benchmark report of M7"
)]
struct Dataset {
    id: String,
    tier: Tier,
    state: State,
    description: String,
    organism: String,
    reference: Option<String>,
    strandedness: Option<String>,
    udg: Option<String>,
    /// Where the library metadata comes from; required when either is given.
    library_source: Option<String>,
    layout: Option<String>,
    platform: Option<String>,
    accession: Option<String>,
    source: Option<String>,
    publication: Option<String>,
    preparation: Option<String>,
    uses: Vec<String>,
    /// What the DamageProfiler paper reports for this sample in Table S1.
    paper: Option<Paper>,
    file: Vec<DataFile>,
}

#[derive(Deserialize, Clone, Copy, PartialEq, Eq)]
#[serde(rename_all = "kebab-case")]
enum Tier {
    Medium,
    Large,
}

#[derive(Deserialize, Clone, Copy, PartialEq, Eq)]
#[serde(rename_all = "kebab-case")]
enum State {
    Ready,
    NeedsPreparation,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
#[allow(
    dead_code,
    reason = "recorded for the benchmark report of M7; only parsed for now"
)]
struct Paper {
    coverage: f64,
    bam_mb: f64,
    mapdamage_s: f64,
    pmdtools_s: Option<f64>,
    damageprofiler_s: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct DataFile {
    name: String,
    url: String,
    bytes: u64,
    sha256: Option<String>,
    md5: Option<String>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Described {
    description: String,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Derived {
    id: String,
    description: String,
    uses: Vec<String>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Open {
    slot: String,
    reason: String,
}

/// Every downloadable file of the manifest, as `<dataset id>/<file name>`, with
/// the SHA-256 the manifest gives for it, if it gives one.
pub fn files() -> Result<std::collections::BTreeMap<String, Option<String>>> {
    let manifest = load(&repository_root())?;
    Ok(manifest
        .dataset
        .iter()
        .flat_map(|dataset| {
            dataset
                .file
                .iter()
                .map(|file| (format!("{}/{}", dataset.id, file.name), file.sha256.clone()))
        })
        .collect())
}

/// Where every downloadable file is kept, `<dataset id>/<file name>`, by its address.
pub fn by_address() -> Result<std::collections::BTreeMap<String, String>> {
    let manifest = load(&repository_root())?;
    Ok(manifest
        .dataset
        .iter()
        .flat_map(|dataset| {
            dataset
                .file
                .iter()
                .map(|file| (file.url.clone(), format!("{}/{}", dataset.id, file.name)))
        })
        .collect())
}

/// The ids of the downloadable datasets.
pub fn ids() -> Result<BTreeSet<String>> {
    let manifest = load(&repository_root())?;
    Ok(manifest.dataset.into_iter().map(|d| d.id).collect())
}

/// What `cargo xtask data` should do.
pub enum Action {
    List,
    Check,
    Fetch { large: bool, ids: Vec<String> },
}

fn repository_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .expect("xtask lives one level below the root")
        .to_path_buf()
}

fn load(root: &Path) -> Result<Manifest> {
    let path = root.join("data/datasets.toml");
    let text = fs::read_to_string(&path).with_context(|| format!("reading {}", path.display()))?;
    let manifest: Manifest =
        toml::from_str(&text).with_context(|| format!("parsing {}", path.display()))?;
    validate(&manifest)?;
    Ok(manifest)
}

fn is_hex(text: &str, len: usize) -> bool {
    text.len() == len
        && text
            .bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}

/// Rules a manifest has to meet beyond its shape.
fn validate(manifest: &Manifest) -> Result<()> {
    let mut ids = BTreeSet::new();
    for d in &manifest.dataset {
        let id = &d.id;
        ensure!(ids.insert(id.as_str()), "dataset id `{id}` is used twice");
        ensure!(
            !id.is_empty()
                && id
                    .bytes()
                    .all(|b| b.is_ascii_lowercase() || b.is_ascii_digit() || b == b'-'),
            "dataset id `{id}` must consist of lowercase letters, digits and hyphens"
        );
        ensure!(
            !d.description.is_empty() && !d.organism.is_empty(),
            "{id}: description and organism are required"
        );
        ensure!(!d.uses.is_empty(), "{id}: say what the dataset is used for");
        ensure!(!d.file.is_empty(), "{id}: no files");
        ensure!(
            d.accession.is_some() || d.source.is_some(),
            "{id}: give an archive accession or name the source"
        );
        if d.strandedness.is_some() || d.udg.is_some() {
            ensure!(
                d.library_source.is_some(),
                "{id}: library metadata needs `library_source`"
            );
        }
        match (d.state, &d.preparation) {
            (State::NeedsPreparation, None) => bail!("{id}: raw reads need a `preparation`"),
            (State::Ready, Some(_)) => bail!("{id}: a ready dataset has no `preparation`"),
            _ => {}
        }
        if let Some(recipes) = &d.preparation {
            // A dataset may name several recipes in prose; each known recipe name must appear whole.
            ensure!(
                manifest
                    .preparation
                    .keys()
                    .any(|name| recipes.contains(name.as_str())),
                "{id}: `preparation` names no recipe from the [preparation] tables"
            );
        }
        if d.tier == Tier::Medium {
            ensure!(
                d.state == State::Ready,
                "{id}: a medium dataset must be ready to use"
            );
        }
        let mut names = BTreeSet::new();
        for f in &d.file {
            let name = &f.name;
            ensure!(
                names.insert(name.as_str()),
                "{id}: file name `{name}` is used twice"
            );
            ensure!(
                !name.is_empty() && !name.contains(['/', '\\']) && !name.starts_with('.'),
                "{id}: `{name}` is not a plain file name"
            );
            ensure!(
                f.url.starts_with("https://") || f.url.starts_with("http://"),
                "{id}: `{name}` needs an http or https address"
            );
            ensure!(f.bytes > 0, "{id}: `{name}` has no size");
            ensure!(
                f.sha256.is_some() || f.md5.is_some(),
                "{id}: `{name}` has no checksum"
            );
            if let Some(sum) = &f.sha256 {
                ensure!(
                    is_hex(sum, 64),
                    "{id}: sha256 of `{name}` is not 64 lowercase hex digits"
                );
            }
            if let Some(sum) = &f.md5 {
                ensure!(
                    is_hex(sum, 32),
                    "{id}: md5 of `{name}` is not 32 lowercase hex digits"
                );
            }
            if f.url.starts_with("http://") {
                ensure!(
                    f.sha256.is_some(),
                    "{id}: `{name}` comes over plain http and needs a sha256"
                );
            }
        }
    }
    for recipe in manifest.preparation.values() {
        ensure!(
            !recipe.description.is_empty(),
            "a preparation recipe has no description"
        );
    }
    for d in &manifest.derived {
        ensure!(
            ids.insert(d.id.as_str()),
            "derived id `{}` is used twice",
            d.id
        );
        ensure!(
            !d.description.is_empty() && !d.uses.is_empty(),
            "{}: description and uses are required",
            d.id
        );
    }
    for o in &manifest.open {
        ensure!(
            !o.slot.is_empty() && !o.reason.is_empty(),
            "an open slot needs `slot` and `reason`"
        );
    }
    Ok(())
}

fn human_size(bytes: u64) -> String {
    const UNITS: [&str; 4] = ["B", "kB", "MB", "GB"];
    let mut value = bytes as f64;
    let mut unit = 0;
    while value >= 1000.0 && unit < UNITS.len() - 1 {
        value /= 1000.0;
        unit += 1;
    }
    if unit == 0 {
        format!("{bytes} B")
    } else {
        format!("{value:.1} {}", UNITS[unit])
    }
}

fn list(manifest: &Manifest) {
    println!(
        "{:<28} {:<7} {:<14} {:>9}  organism",
        "id", "tier", "state", "download"
    );
    for d in &manifest.dataset {
        let tier = if d.tier == Tier::Medium {
            "medium"
        } else {
            "large"
        };
        let state = if d.state == State::Ready {
            "ready"
        } else {
            "needs-preparation"
        };
        let bytes = d.file.iter().map(|f| f.bytes).sum();
        println!(
            "{:<28} {:<7} {:<14} {:>9}  {}",
            d.id,
            tier,
            state,
            human_size(bytes),
            d.organism
        );
    }
    println!("\nderived, not downloaded:");
    for d in &manifest.derived {
        println!("  {}", d.id);
    }
    println!("\nwithout a dataset yet:");
    for o in &manifest.open {
        println!("  {}", o.slot);
    }
}

/// Size and checksums of a file on disk against the manifest entry.
fn verify(path: &Path, expected: &DataFile) -> Result<()> {
    let mut file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let (mut sha, mut md, mut bytes) = (Sha256::new(), Md5::new(), 0u64);
    let mut buffer = vec![0u8; 1 << 20];
    loop {
        let n = file.read(&mut buffer)?;
        if n == 0 {
            break;
        }
        bytes += n as u64;
        sha.update(&buffer[..n]);
        md.update(&buffer[..n]);
    }
    let hex = |digest: &[u8]| {
        digest
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect::<String>()
    };
    ensure!(
        bytes == expected.bytes,
        "size is {bytes} bytes, expected {}",
        expected.bytes
    );
    if let Some(sum) = &expected.sha256 {
        let got = hex(&sha.finalize());
        ensure!(&got == sum, "sha256 is {got}, expected {sum}");
    }
    if let Some(sum) = &expected.md5 {
        let got = hex(&md.finalize());
        ensure!(&got == sum, "md5 is {got}, expected {sum}");
    }
    Ok(())
}

fn fetch_file(dir: &Path, file: &DataFile) -> Result<()> {
    let target = dir.join(&file.name);
    if target.exists() {
        match verify(&target, file) {
            Ok(()) => {
                println!("  ok       {}", file.name);
                return Ok(());
            }
            Err(err) => bail!(
                "{} exists but does not match the manifest ({err}); remove it to download again",
                target.display()
            ),
        }
    }
    let part = dir.join(format!("{}.part", file.name));
    println!("  fetching {} ({})", file.name, human_size(file.bytes));
    // `--continue-at -` resumes an interrupted download of the same file.
    // `--retry` alone tries again after a timeout or a busy server, and not
    // when the connection is cut in the middle of a file, which is how a
    // download from ENA failed on a CI runner (curl error 56).
    let status = Command::new("curl")
        .args([
            "--fail",
            "--location",
            "--silent",
            "--show-error",
            "--retry",
            "5",
            "--retry-all-errors",
            "--continue-at",
            "-",
        ])
        .arg("--output")
        .arg(&part)
        .arg(&file.url)
        .status()
        .context("running curl")?;
    ensure!(status.success(), "curl failed for {}", file.url);
    verify(&part, file).with_context(|| {
        format!(
            "{} was downloaded but is not the expected file",
            part.display()
        )
    })?;
    fs::rename(&part, &target)?;
    println!("  verified {}", file.name);
    Ok(())
}

fn fetch(root: &Path, manifest: &Manifest, large: bool, ids: &[String]) -> Result<()> {
    for id in ids {
        ensure!(
            manifest.dataset.iter().any(|d| &d.id == id),
            "no dataset `{id}` in data/datasets.toml"
        );
    }
    let selected: Vec<&Dataset> = manifest
        .dataset
        .iter()
        .filter(|d| {
            if ids.is_empty() {
                d.tier == Tier::Medium
            } else {
                ids.contains(&d.id)
            }
        })
        .collect();
    for d in &selected {
        ensure!(
            d.tier == Tier::Medium || large,
            "`{}` is a large dataset ({}); pass --large to download it",
            d.id,
            human_size(d.file.iter().map(|f| f.bytes).sum())
        );
    }
    for d in selected {
        println!("{}", d.id);
        let dir = root.join("data/cache/datasets").join(&d.id);
        fs::create_dir_all(&dir)?;
        for file in &d.file {
            fetch_file(&dir, file).with_context(|| format!("dataset {}", d.id))?;
        }
    }
    Ok(())
}

pub fn run(action: Action) -> Result<()> {
    let root = repository_root();
    let manifest = load(&root)?;
    match action {
        Action::List => list(&manifest),
        Action::Check => println!(
            "data/datasets.toml is valid: {} datasets, {} derived, {} open slots",
            manifest.dataset.len(),
            manifest.derived.len(),
            manifest.open.len()
        ),
        Action::Fetch { large, ids } => fetch(&root, &manifest, large, &ids)?,
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_committed_manifest_is_valid() {
        load(&repository_root()).expect("data/datasets.toml must parse and pass validation");
    }

    fn minimal(file: &str) -> String {
        format!(
            r#"
            preparation = {{}}
            derived = []
            open = []
            [[dataset]]
            id = "a"
            tier = "medium"
            state = "ready"
            description = "d"
            organism = "o"
            source = "s"
            uses = ["u"]
            [[dataset.file]]
            {file}
            "#
        )
    }

    fn check(file: &str) -> Result<()> {
        validate(&toml::from_str::<Manifest>(&minimal(file))?)
    }

    #[test]
    fn a_file_needs_a_checksum() {
        let sha = "a".repeat(64);
        assert!(
            check(
                &format!(r#"name = "f", url = "https://x/f", bytes = 1, sha256 = "{sha}""#)
                    .replace(", ", "\n")
            )
            .is_ok()
        );
        assert!(
            check(&r#"name = "f", url = "https://x/f", bytes = 1"#.replace(", ", "\n")).is_err()
        );
    }

    #[test]
    fn plain_http_needs_sha256() {
        let md5 = "a".repeat(32);
        assert!(
            check(
                &format!(r#"name = "f", url = "http://x/f", bytes = 1, md5 = "{md5}""#)
                    .replace(", ", "\n")
            )
            .is_err()
        );
    }

    #[test]
    fn file_names_cannot_leave_the_dataset_directory() {
        let sha = "a".repeat(64);
        assert!(
            check(
                &format!(r#"name = "../f", url = "https://x/f", bytes = 1, sha256 = "{sha}""#)
                    .replace(", ", "\n")
            )
            .is_err()
        );
    }
}
