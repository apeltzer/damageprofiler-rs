//! `cargo xtask determinism`: what the program writes and says, as checksums,
//! to compare between platforms.
//!
//! Every output has to be the same on every platform, byte for byte
//! (`docs/decisions/0008-determinism.md`). This runs both commands of the
//! release build on every alignment file of the fixtures, without a reference
//! and with each FASTA file there, and on generated reads with the options that
//! change what is counted. It writes one line for every file of every output
//! folder, for the messages and for the exit code, with the SHA-256 of what
//! was written. CI runs it on each platform and compares the lists; a list made
//! on one machine can be compared with one from another with `diff`.
//!
//! Paths are relative and the folders numbered, so that nothing in the output
//! depends on where the repository lies.

#[path = "../../crates/damageprofiler-core/tests/common/many_reads.rs"]
mod many_reads;

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use anyhow::{Context, Result, ensure};
use sha2::{Digest, Sha256};

use crate::{differential, golden};

/// What `cargo xtask determinism` is asked for.
pub struct Options {
    /// The program to run; built with `cargo build --release` if not given.
    pub binary: Option<PathBuf>,
    /// Where the list goes.
    pub out: PathBuf,
    /// Also the runs of `tests/differential/runs.toml` on real data, as far as
    /// their inputs are there.
    pub real: bool,
}

/// One start of the program.
struct Run {
    /// What it is, for the list.
    name: String,
    /// Its arguments, without `-o`.
    args: Vec<String>,
    /// The directory it is started in, from which its paths are relative.
    directory: PathBuf,
}

/// Fewer runs than this means that the fixtures were not found.
const LEAST_RUNS: usize = 500;

/// Where the program writes, below the working directory of a run: the
/// repository, or for the runs on real data their own directory.
const OUT: &str = "target/determinism/out";
const OUT_REAL: &str = "out";

/// The alignment files of the fixtures, relative to the repository.
fn fixture_inputs(root: &Path) -> Result<Vec<String>> {
    let mut inputs = Vec::new();
    for directory in [
        "tests/fixtures",
        "tests/fixtures/bam",
        "tests/fixtures/cram",
        "tests/fixtures/regions",
    ] {
        for entry in fs::read_dir(root.join(directory)).with_context(|| directory.to_owned())? {
            let name = entry?.file_name().to_string_lossy().into_owned();
            if [".sam", ".sam.gz", ".bam", ".cram"]
                .iter()
                .any(|end| name.ends_with(end))
            {
                inputs.push(format!("{directory}/{name}"));
            }
        }
    }
    inputs.sort();
    Ok(inputs)
}

/// The FASTA files of the fixtures, relative to the repository.
fn fixture_references(root: &Path) -> Result<Vec<String>> {
    let mut references: Vec<String> = fs::read_dir(root.join("tests/fixtures"))?
        .map(|entry| Ok(entry?.file_name().to_string_lossy().into_owned()))
        .collect::<Result<Vec<_>>>()?
        .into_iter()
        .filter(|name| name.ends_with(".fa"))
        .map(|name| format!("tests/fixtures/{name}"))
        .collect();
    references.sort();
    Ok(references)
}

fn strings(args: &[&str]) -> Vec<String> {
    args.iter().map(|&arg| arg.to_owned()).collect()
}

/// Every fixture through both commands, without a reference and with each,
/// and through `profile` with the tables of mapDamage.
fn fixture_runs(root: &Path) -> Result<Vec<Run>> {
    let mut runs = Vec::new();
    let references = fixture_references(root)?;
    for input in fixture_inputs(root)? {
        for reference in std::iter::once(None).chain(references.iter().map(Some)) {
            for command in [
                &["profile"][..],
                &["profile", "--emit", "mapdamage-2.2.3"],
                &["profile", "--emit", "pmdtools-0.60", "--treatment", "half"],
                &["profile", "--around", "25", "--by", "reference"],
                &["legacy"],
            ] {
                // Reference bases next to the reads need a reference.
                if command.contains(&"--around") && reference.is_none() {
                    continue;
                }
                let mut args = strings(command);
                args.extend(strings(&["-i", &input]));
                if let Some(reference) = reference {
                    args.extend(strings(&["-r", reference]));
                }
                runs.push(Run {
                    name: args.join(" "),
                    args,
                    directory: root.to_path_buf(),
                });
            }
        }
    }
    let regions = "tests/fixtures/regions";
    for bed in [
        "at_the_edge.bed",
        "edges.bed",
        "scattered.bed",
        "sites.bed",
        "wide.bed",
    ] {
        for input in ["reads.bam", "reads.cram", "reads.sam.gz"] {
            // Written with their MD tags, so no reference is needed.
            let args = strings(&[
                "profile",
                "-i",
                &format!("{regions}/{input}"),
                "--regions",
                &format!("{regions}/{bed}"),
            ]);
            runs.push(Run {
                name: args.join(" "),
                args,
                directory: root.to_path_buf(),
            });
        }
    }
    // Reference positions taken as N: from the tags and from the FASTA, with
    // the files of both other tools, and on many sequences with threads.
    let mask = "tests/fixtures/mask/library_mask.bed";
    for input in [
        "tests/fixtures/library.sam",
        "tests/fixtures/library_pairs.sam",
    ] {
        for reference in [
            &[][..],
            &["-r", "tests/fixtures/library.fa", "--around", "10"],
        ] {
            let mut args = strings(&[
                "profile",
                "-i",
                input,
                "--mask-bed",
                mask,
                "--emit",
                "mapdamage-2.2.3,pmdtools-0.60",
                "--treatment",
                "full",
            ]);
            args.extend(strings(reference));
            runs.push(Run {
                name: args.join(" "),
                args,
                directory: root.to_path_buf(),
            });
        }
    }
    for input in ["reads.bam", "reads.cram", "reads.sam.gz"] {
        let args = strings(&[
            "profile",
            "-i",
            &format!("{regions}/{input}"),
            "--mask-bed",
            &format!("{regions}/scattered.bed"),
            "--by",
            "reference",
            "--threads",
            "4",
        ]);
        runs.push(Run {
            name: args.join(" "),
            args,
            directory: root.to_path_buf(),
        });
    }
    // The kinds of library, and groups whose damage shows another one.
    for (input, more) in [
        ("ds_none", &["--window", "24"][..]),
        ("ds_half", &["--treatment", "half"]),
        ("ds_full", &[]),
        ("ss_none", &[]),
        ("ss_half", &["--library", "ss"]),
        ("ss_none_short", &["--library", "ss"]),
        ("modern", &[]),
        (
            "mixed",
            &["--by", "read-group", "--library", "ss", "--threads", "3"],
        ),
    ] {
        let mut args = strings(&[
            "profile",
            "-i",
            &format!("tests/fixtures/kinds/{input}.bam"),
        ]);
        args.extend(strings(more));
        runs.push(Run {
            name: args.join(" "),
            args,
            directory: root.to_path_buf(),
        });
    }
    Ok(runs)
}

/// A FASTA file for the sequences of the generated reads, of bases that do not
/// depend on the reads. With it, the reference bases of the reads come from
/// it and not from their `MD` tags, which give other bases for most reads, so
/// the runs with it also show how those reads are counted and reported.
fn generated_reference() -> String {
    let mut text = String::new();
    let mut state: u64 = 0x2545_f491_4f6c_dd1d;
    for (name, length) in many_reads::REFERENCES {
        text.push_str(&format!(">{name}\n"));
        for at in 0..length {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            // Some lowercase and some N, as in a soft-masked reference.
            let base = b"ACGTacgtN"[(state >> 33) as usize % 9];
            text.push(char::from(base));
            if at % 60 == 59 || at + 1 == length {
                text.push('\n');
            }
        }
    }
    text
}

/// Generated reads, with the options that change what is counted, with
/// other kinds of library and with several threads. The reads are in no order, so with the reference only the
/// bases around each read are read from it, once a thread sees that.
fn generated_runs(root: &Path, work: &Path) -> Result<Vec<Run>> {
    let file = work.join("many.sam");
    fs::write(&file, many_reads::sam(&many_reads::records(20_000)))?;
    fs::write(work.join("many.fa"), generated_reference())?;
    let input = "target/determinism/many.sam";
    let reference = "target/determinism/many.fa";
    let mut runs = Vec::new();
    for options in [
        &["profile"][..],
        &["profile", "--threads", "4"],
        &["profile", "--window", "7"],
        &["profile", "--window", "300"],
        &["profile", "--by", "reference"],
        &["profile", "--emit", "mapdamage-2.2.3", "--threads", "4"],
        &["profile", "--emit", "mapdamage-2.2.3", "--min-baseq", "20"],
        &["profile", "-r", reference],
        &[
            "profile",
            "-r",
            reference,
            "--threads",
            "4",
            "--by",
            "reference",
        ],
        &[
            "profile",
            "-r",
            reference,
            "--around",
            "3",
            "--emit",
            "mapdamage-2.2.3",
            "--threads",
            "3",
        ],
        &["legacy", "-r", reference, "--threads", "4"],
        &[
            "profile",
            "-r",
            reference,
            "--library",
            "ss",
            "--treatment",
            "half",
            "--threads",
            "4",
            "--by",
            "reference",
        ],
        &["profile", "--treatment", "full", "--threads", "3"],
        &[
            "profile",
            "--emit",
            "pmdtools-0.60",
            "--treatment",
            "full",
            "--threads",
            "4",
        ],
        &[
            "profile",
            "-r",
            reference,
            "--emit",
            "pmdtools-0.60,mapdamage-2.2.3",
            "--min-baseq",
            "20",
            "--threads",
            "3",
        ],
        &[
            "profile",
            "--subsample",
            "0.3",
            "--seed",
            "2",
            "--max-reads",
            "1500",
        ],
        &["legacy"],
        &["legacy", "--threads", "4"],
        &["legacy", "--compat", "fixed"],
        &["legacy", "-s", "chrB,chrA", "-only_merged"],
        &["legacy", "-t", "30"],
    ] {
        let mut args = strings(options);
        args.extend(strings(&["-i", input]));
        runs.push(Run {
            name: args.join(" "),
            args,
            directory: root.to_path_buf(),
        });
    }
    Ok(runs)
}

/// `fit` on summary files that `profile` writes first, with every option, and
/// on groups, a single-stranded library and reads without damage.
fn fit_runs(root: &Path, binary: &Path) -> Result<Vec<Run>> {
    let mut runs = Vec::new();
    for (name, options) in [
        (
            "simulated",
            &[
                "-i",
                "tests/fixtures/simulated.sam",
                "-r",
                "tests/fixtures/simulated.fa",
            ][..],
        ),
        (
            "mixed",
            &["-i", "tests/fixtures/kinds/mixed.bam", "--by", "read-group"],
        ),
        (
            "ss_none",
            &["-i", "tests/fixtures/kinds/ss_none.bam", "--library", "ss"],
        ),
        ("modern", &["-i", "tests/fixtures/kinds/modern.bam"]),
        ("two_refs", &["-i", "tests/fixtures/two_refs.sam"]),
        // One read, and none.
        ("single", &["-i", "tests/fixtures/single_fwd.sam"]),
        ("empty", &["-i", "tests/fixtures/header_only.sam"]),
        (
            "decay",
            &["-i", "tests/fixtures/decay/decay.bam", "--by", "reference"],
        ),
    ] {
        let folder = format!("target/determinism/fit/{name}");
        let status = Command::new(binary)
            .current_dir(root)
            .args(["profile", "--no-plots", "--no-report", "-o", &folder])
            .args(options)
            .stderr(Stdio::null())
            .status()
            .with_context(|| format!("starting {}", binary.display()))?;
        ensure!(status.success(), "profile failed on {name}");
        for more in [
            &[][..],
            &["--jukes-cantor", "--nicks", "raw"],
            &["--nicks", "fixed", "--positions", "20"],
            &["--different-overhangs"],
            &["--ends", "5p"],
            &["--ends", "3p"],
            &[
                "--mcmc",
                "--iter",
                "2000",
                "--burn",
                "500",
                "--emit",
                "mapdamage-2.2.3",
            ],
            &[
                "--mcmc",
                "--iter",
                "2000",
                "--burn",
                "500",
                "--seed",
                "9",
                "--var-disp",
                "--different-overhangs",
                "--threads",
                "2",
            ],
        ] {
            let mut args = strings(&["fit", "-i", &format!("{folder}/damageprofiler-rs.json")]);
            args.extend(strings(more));
            runs.push(Run {
                name: args.join(" "),
                args,
                directory: root.to_path_buf(),
            });
        }
    }
    Ok(runs)
}

/// `score` on every fixture, with the reads and the table written, in both
/// rule sets and all three formats.
fn score_runs(root: &Path) -> Result<Vec<Run>> {
    let mut runs = Vec::new();
    let references = fixture_references(root)?;
    let mut add = |input: &str, reference: Option<&String>, more: &[&str]| {
        let mut args = strings(&["score", "-i", input]);
        if let Some(reference) = reference {
            args.extend(strings(&["-r", reference]));
        }
        args.extend(strings(more));
        runs.push(Run {
            name: args.join(" "),
            args,
            directory: root.to_path_buf(),
        });
    };
    for input in fixture_inputs(root)? {
        add(&input, None, &[]);
        let ss = ["--compat", "pmdtools-0.60", "--library", "ss"];
        add(&input, None, &ss);
        for reference in &references {
            add(&input, Some(reference), &["--output-format", "cram"]);
        }
    }
    let many = "target/determinism/many.sam";
    for more in [
        &[][..],
        &["--threads", "4", "--library", "ss", "--treatment", "half"],
        &[
            "--threads",
            "3",
            "--threshold",
            "0",
            "--output-format",
            "sam",
        ],
        &["--compat", "pmdtools-0.60", "--treatment", "full"],
    ] {
        add(many, None, more);
    }
    Ok(runs)
}

/// `profile` that writes the scores too, on every fixture and on the
/// generated reads.
fn one_pass_runs(root: &Path) -> Result<Vec<Run>> {
    let mut runs = Vec::new();
    let mut add = |input: &str, more: &[&str]| {
        let mut args = strings(&["profile", "-i", input]);
        args.extend(strings(&["--score-table", "{out}/scores.tsv"]));
        args.extend(strings(&["--score-output", "{out}/reads.bam"]));
        args.extend(strings(more));
        runs.push(Run {
            name: args.join(" "),
            args,
            directory: root.to_path_buf(),
        });
    };
    for input in fixture_inputs(root)? {
        add(&input, &[]);
        for reference in fixture_references(root)? {
            add(&input, &["-r", &reference, "--library", "ss"]);
        }
    }
    let many = "target/determinism/many.sam";
    add(many, &["--threads", "4", "--by", "reference"]);
    let some = ["--score-threshold", "0", "--subsample", "0.5"];
    add(many, &[&some[..], &["--threads", "3"]].concat());
    Ok(runs)
}

/// `rescale` on every fixture in both rule sets, and on the generated reads.
fn rescale_runs(root: &Path) -> Result<Vec<Run>> {
    let mut runs = Vec::new();
    let references = fixture_references(root)?;
    let mut add = |input: &str, reference: Option<&String>, more: &[&str]| {
        let mut args = strings(&["rescale", "-i", input]);
        args.extend(strings(&["--correction", "tests/fixtures/rescale.csv"]));
        if let Some(reference) = reference {
            args.extend(strings(&["-r", reference]));
        }
        args.extend(strings(more));
        runs.push(Run {
            name: args.join(" "),
            args,
            directory: root.to_path_buf(),
        });
    };
    let compat = ["--compat", "mapdamage-2.2.3", "--output-format", "sam"];
    for input in fixture_inputs(root)? {
        add(&input, None, &[]);
        for reference in &references {
            add(&input, Some(reference), &compat);
        }
    }
    let many = "target/determinism/many.sam";
    add(many, None, &["--threads", "4"]);
    add(many, None, &compat);
    Ok(runs)
}

/// `trim` on every fixture: masked, clipped, and only what damage can have
/// changed, by both sets of rules.
fn trim_runs(root: &Path) -> Result<Vec<Run>> {
    let mut runs = Vec::new();
    let references = fixture_references(root)?;
    let mut add = |input: &str, reference: Option<&String>, more: &[&str]| {
        let mut args = strings(&["trim", "-i", input]);
        if let Some(reference) = reference {
            args.extend(strings(&["-r", reference]));
        }
        args.extend(strings(more));
        runs.push(Run {
            name: args.join(" "),
            args,
            directory: root.to_path_buf(),
        });
    };
    let apart = ["--length-5p", "7", "--length-3p", "3"];
    let clip = [&apart[..], &["--soft-clip", "--output-format", "sam"]].concat();
    let damage = [&apart[..], &["--only-damage", "--treatment", "half"]].concat();
    let compat = [&clip[..], &["--compat", "bamutil-1.0.15"]].concat();
    for input in fixture_inputs(root)? {
        add(&input, None, &["--treatment", "none"]);
        add(&input, None, &compat);
        for reference in &references {
            add(&input, Some(reference), &clip);
            add(&input, Some(reference), &damage);
        }
    }
    let many = "target/determinism/many.sam";
    add(many, None, &[&clip[..], &["--threads", "4"]].concat());
    add(many, None, &[&damage[..], &["--threads", "3"]].concat());
    Ok(runs)
}

/// The file for the reads of a run, named after its format.
fn scored_file(run: &Run) -> String {
    let format = run
        .args
        .iter()
        .position(|arg| arg == "--output-format")
        .map_or("bam", |at| &run.args[at + 1]);
    format!("reads.{format}")
}

/// The runs on real data of the differential suite whose inputs are there:
/// `legacy` with the arguments of the run, and `profile` with its input and
/// reference. They are started where `cargo xtask differential` left its
/// derived files.
fn real_runs(root: &Path, work: &Path) -> Result<Vec<Run>> {
    let directory = work.join("real");
    fs::create_dir_all(&directory)?;
    let data = root.join("data/cache/datasets");
    let derived = root.join("target/differential/derived");
    for (name, target) in [("data", &data), ("derived", &derived)] {
        let link = directory.join(name);
        if fs::symlink_metadata(&link).is_err() {
            differential::link(target, &link)?;
        }
    }
    let mut runs = Vec::new();
    let mut missing = 0;
    for (name, commands) in differential::runs(root)? {
        let there = commands
            .iter()
            .flatten()
            .filter(|arg| arg.starts_with("data/") || arg.starts_with("derived/"))
            .all(|path| directory.join(path).exists());
        if !there {
            missing += 1;
            continue;
        }
        for args in commands {
            runs.push(Run {
                name: format!("{name}: {}", args.join(" ")),
                args,
                directory: directory.clone(),
            });
        }
    }
    if missing > 0 {
        eprintln!(
            "{missing} runs on real data left out: their inputs are not there \
             (`cargo xtask data fetch` and `cargo xtask differential` make them)"
        );
    }
    Ok(runs)
}

fn sha256(bytes: &[u8]) -> String {
    golden::hex(&Sha256::digest(bytes))
}

/// Every file below `directory`, by its path from there with `/` between the
/// parts, and its checksum.
fn checksums(directory: &Path) -> Result<BTreeMap<String, String>> {
    let mut files = BTreeMap::new();
    let mut pending = vec![directory.to_path_buf()];
    while let Some(next) = pending.pop() {
        let Ok(entries) = fs::read_dir(&next) else {
            continue;
        };
        for entry in entries {
            let path = entry?.path();
            if path.is_dir() {
                pending.push(path);
            } else {
                let name = path
                    .strip_prefix(directory)?
                    .components()
                    .map(|part| part.as_os_str().to_string_lossy().into_owned())
                    .collect::<Vec<_>>()
                    .join("/");
                files.insert(name, sha256(&fs::read(&path)?));
            }
        }
    }
    Ok(files)
}

/// Runs one, and gives its lines of the list.
fn execute(binary: &Path, number: usize, run: &Run) -> Result<Vec<String>> {
    let base = if run.directory.ends_with("real") {
        OUT_REAL
    } else {
        OUT
    };
    let out = format!("{base}/{number:04}");
    let folder = run.directory.join(&out);
    if folder.exists() {
        fs::remove_dir_all(&folder)?;
    }
    let mut command = Command::new(binary);
    // Files that hold reads name the program as it was called.
    #[cfg(unix)]
    std::os::unix::process::CommandExt::arg0(&mut command, "damageprofiler-rs");
    command
        .current_dir(&run.directory)
        .args(run.args.iter().map(|arg| arg.replace("{out}", &out)));
    if ["score", "rescale", "trim"].contains(&&*run.args[0]) {
        fs::create_dir_all(&folder)?;
        command.args(["-o", &format!("{out}/{}", scored_file(run))]);
        if run.args[0] == "score" {
            command.args(["--table", &format!("{out}/scores.tsv")]);
        }
    } else {
        command.args(["-o", &out]);
    }
    let output = command
        .stdin(Stdio::null())
        .output()
        .with_context(|| format!("starting {}", binary.display()))?;
    // Kept next to the folder, to see what differs when the checksums do.
    let messages = run.directory.join(base).join(format!("{number:04}.stderr"));
    fs::create_dir_all(run.directory.join(base))?;
    fs::write(messages, &output.stderr)?;
    let mut lines = vec![
        format!(
            "{}\texit\t{}",
            run.name,
            output
                .status
                .code()
                .map_or("signal".to_owned(), |code| code.to_string())
        ),
        format!("{}\tstdout\t{}", run.name, sha256(&output.stdout)),
        format!("{}\tstderr\t{}", run.name, sha256(&output.stderr)),
    ];
    for (file, checksum) in checksums(&folder)? {
        lines.push(format!("{}\tfile {file}\t{checksum}", run.name));
    }
    Ok(lines)
}

pub fn run(options: &Options) -> Result<()> {
    let root = golden::repo_root()?;
    let binary = match &options.binary {
        Some(binary) => {
            fs::canonicalize(binary).with_context(|| format!("the program {}", binary.display()))?
        }
        None => {
            let status = Command::new(env!("CARGO"))
                .current_dir(&root)
                .args(["build", "--release", "--package", "damageprofiler-rs"])
                .status()
                .context("building damageprofiler-rs")?;
            ensure!(status.success(), "building damageprofiler-rs failed");
            root.join("target/release")
                .join(format!("damageprofiler-rs{}", std::env::consts::EXE_SUFFIX))
        }
    };
    let work = root.join("target/determinism");
    for old in [work.join("out"), work.join("real").join(OUT_REAL)] {
        if old.exists() {
            fs::remove_dir_all(old)?;
        }
    }
    fs::create_dir_all(&work)?;

    let mut runs = fixture_runs(&root)?;
    runs.extend(generated_runs(&root, &work)?);
    runs.extend(fit_runs(&root, &binary)?);
    runs.extend(score_runs(&root)?);
    runs.extend(one_pass_runs(&root)?);
    runs.extend(rescale_runs(&root)?);
    runs.extend(trim_runs(&root)?);
    ensure!(
        runs.len() >= LEAST_RUNS,
        "only {} runs: are the fixtures there?",
        runs.len()
    );
    if options.real {
        runs.extend(real_runs(&root, &work)?);
    }

    let mut lines = vec![
        "# Written by `cargo xtask determinism`: run, what, and the exit code or the SHA-256 of the bytes"
            .to_owned(),
    ];
    let mut files = 0;
    for (number, run) in runs.iter().enumerate() {
        let more = execute(&binary, number, run).with_context(|| run.name.clone())?;
        files += more.len() - 3;
        lines.extend(more);
    }
    let mut text = lines.join("\n");
    text.push('\n');
    if let Some(parent) = options.out.parent() {
        fs::create_dir_all(parent)?;
    }
    fs::write(&options.out, text).with_context(|| options.out.display().to_string())?;
    println!(
        "{} runs, {files} files; the list is in {}",
        runs.len(),
        options.out.display()
    );
    Ok(())
}
