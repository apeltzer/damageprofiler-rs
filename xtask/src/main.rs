//! Developer tasks for damageprofiler-rs, run as `cargo xtask <task>`.

use std::path::PathBuf;
use std::process::ExitCode;

use clap::{Parser, Subcommand};

mod bench;
mod data;
mod determinism;
mod differential;
mod docs;
#[cfg(test)]
mod evidence;
mod golden;
mod regression;
mod release;
mod scale;
mod screenshots;
mod tutorials;

/// Developer tasks for damageprofiler-rs.
#[derive(Parser)]
#[command(name = "xtask")]
struct Cli {
    #[command(subcommand)]
    task: Task,
}

#[derive(Subcommand)]
enum Task {
    /// Run the pinned original tools on the golden cases and store their output with provenance
    Golden {
        /// Compare against the stored output instead of replacing it; fails on any difference
        #[arg(long)]
        check: bool,
        /// Only run cases whose path contains this text
        filter: Option<String>,
    },
    /// Run DamageProfiler 1.1 and this tool on the real data of `tests/differential/runs.toml` and compare
    Differential {
        /// Write the validation record `tests/differential/record.md` when every run passes
        #[arg(long)]
        record: bool,
        /// Only runs whose name contains this text
        filter: Option<String>,
    },
    /// Give the tool more than 2^31 records as one stream and check every count
    Scale {
        /// Copies of the input; without it, the fewest that pass 2^31 records
        #[arg(long)]
        copies: Option<u64>,
        /// Threads of the tool
        #[arg(long, default_value_t = 8)]
        threads: usize,
        /// Write the record `tests/scale/record.md`
        #[arg(long)]
        record: bool,
    },
    /// List, validate or download the datasets named in `data/datasets.toml`
    Data {
        #[command(subcommand)]
        action: DataAction,
    },
    /// Run both commands on every fixture and on generated reads, and list a checksum of everything they write
    Determinism {
        /// The program to run; without it, the release build of this repository
        #[arg(long)]
        binary: Option<PathBuf>,
        /// Where the list goes
        #[arg(long, default_value = "target/determinism/checksums.tsv")]
        out: PathBuf,
        /// Also the runs on real data of `tests/differential/runs.toml` whose inputs are there
        #[arg(long)]
        real: bool,
    },
    /// The benchmark against the original tools, `benchmarks/manifest.toml`
    Bench {
        #[command(subcommand)]
        action: BenchAction,
    },
    /// Compare processor time and peak memory of two builds of the tool
    Regression {
        /// The program before the change
        #[arg(long)]
        base: PathBuf,
        /// The program with it; without it, the release build of this repository
        #[arg(long)]
        head: Option<PathBuf>,
    },
    /// Run the commands of the pages in `docs/tutorials` and compare what they print with the pages
    Tutorials {
        /// Put what they print into the pages
        #[arg(long)]
        write: bool,
        /// Only pages whose name contains this text
        filter: Option<String>,
    },
    /// Write the command reference `docs/commands` from what the program's help says
    Docs {
        /// Write nothing; fail if the reference is out of date
        #[arg(long)]
        check: bool,
    },
    /// Make the pictures of plots, report and `MultiQC` in the documentation; needs `MultiQC` and Chrome
    Screenshots {
        /// Write nothing; fail if the plots are out of date. Needs neither `MultiQC` nor Chrome
        #[arg(long)]
        check: bool,
    },
    /// What the workflow `release.yml` needs: the check before a release, its notes and archives
    Release {
        #[command(subcommand)]
        action: ReleaseAction,
    },
}

#[derive(Subcommand)]
enum ReleaseAction {
    /// Check that every place has the same version, and with a tag that all is ready for it
    Check {
        /// The tag of the release, such as v1.0.0
        #[arg(long)]
        tag: Option<String>,
    },
    /// Print the section of `CHANGELOG.md` for the version
    Notes,
    /// Pack a built program and its licences into a `.tar.gz` file
    Archive {
        /// The platform it was built for, as Rust calls it
        #[arg(long)]
        target: String,
        /// The program; it has to run on this machine
        #[arg(long)]
        binary: PathBuf,
        /// The folder for the archive
        #[arg(long, default_value = "target/dist")]
        out: PathBuf,
    },
    /// Write the recipe for Bioconda with version and checksum of the released sources
    Recipe {
        /// The sources of this commit on GitHub instead of those of the release, to try the recipe
        #[arg(long)]
        commit: Option<String>,
        /// The folder for `recipes/damageprofiler-rs`
        #[arg(long, default_value = "target/bioconda")]
        out: PathBuf,
    },
}

#[derive(Subcommand)]
enum DataAction {
    /// Show every dataset with its tier, state and download size
    List,
    /// Validate the manifest without downloading anything
    Check,
    /// Download datasets into `data/cache/datasets` and verify size and checksums
    Fetch {
        /// Allow datasets of the large tier
        #[arg(long)]
        large: bool,
        /// Dataset ids; without any, every dataset of the medium tier
        ids: Vec<String>,
    },
}

#[derive(Subcommand)]
enum BenchAction {
    /// Validate the manifest without downloading or running anything
    Check,
    /// Show the commands of every task
    List {
        /// Only commands whose id contains this text
        filter: Option<String>,
    },
    /// Install and build the original tools into `data/cache/benchmarks` and check their versions
    Setup,
    /// Make the inputs from the downloaded datasets, and describe them
    Prepare {
        /// Write the record `benchmarks/inputs.md`, of the inputs that are there
        #[arg(long)]
        record: bool,
        /// Run DamageProfiler 1.1 and `legacy` on them and compare their files
        #[arg(long)]
        verify: bool,
        /// Only these inputs, and those they are made from; without any, all
        ids: Vec<String>,
    },
    /// Run every command once on a small input and check that it writes what it should
    Try {
        /// Another input than the small one of the task
        #[arg(long)]
        input: Option<String>,
        /// Write the record `benchmarks/trial.md`
        #[arg(long, conflicts_with_all = ["filter", "input"])]
        record: bool,
        /// Only commands whose id contains this text
        filter: Option<String>,
    },
    /// Time commands with hyperfine and add the measurements to `benchmarks/results`
    Run {
        /// Only these inputs, separated by commas; without it, those of each task
        #[arg(long, value_delimiter = ',')]
        input: Vec<String>,
        /// Threads of the tools that take them; other tools are left out above one
        #[arg(long)]
        threads: Option<u32>,
        /// Measure again what has a measurement already
        #[arg(long)]
        again: bool,
        /// Only commands whose id contains one of these texts, separated by commas
        #[arg(value_delimiter = ',')]
        filter: Vec<String>,
    },
    /// Fill the tables of `docs/benchmarks.md` and draw its charts from `benchmarks/results`
    Report,
}

fn report(result: anyhow::Result<()>) -> ExitCode {
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(err) => {
            eprintln!("error: {err:#}");
            ExitCode::FAILURE
        }
    }
}

fn main() -> ExitCode {
    match Cli::parse().task {
        Task::Golden { check, filter } => report(golden::run(check, filter.as_deref())),
        Task::Differential { record, filter } => {
            report(differential::run(filter.as_deref(), record))
        }
        Task::Scale {
            copies,
            threads,
            record,
        } => report(scale::run(&scale::Options {
            copies,
            threads,
            record,
        })),
        Task::Data { action } => report(data::run(match action {
            DataAction::List => data::Action::List,
            DataAction::Check => data::Action::Check,
            DataAction::Fetch { large, ids } => data::Action::Fetch { large, ids },
        })),
        Task::Determinism { binary, out, real } => {
            report(determinism::run(&determinism::Options {
                binary,
                out,
                real,
            }))
        }
        Task::Regression { base, head } => {
            report(regression::run(&regression::Options { base, head }))
        }
        Task::Bench { action } => report(match action {
            BenchAction::Check => bench::check(),
            BenchAction::List { filter } => bench::list(filter.as_deref()),
            BenchAction::Setup => bench::setup(),
            BenchAction::Report => bench::report(),
            BenchAction::Prepare {
                record,
                verify,
                ids,
            } => bench::prepare(&ids, record, verify),
            BenchAction::Try {
                input,
                record,
                filter,
            } => bench::try_all(filter.as_deref(), input.as_deref(), record),
            BenchAction::Run {
                input,
                threads,
                again,
                filter,
            } => bench::run(&bench::Options {
                inputs: input,
                threads,
                again,
                filter,
            }),
        }),
        Task::Tutorials { write, filter } => report(tutorials::run(filter.as_deref(), write)),
        Task::Docs { check } => report(docs::run(check)),
        Task::Screenshots { check } => report(screenshots::run(check)),
        Task::Release { action } => report(match action {
            ReleaseAction::Check { tag } => release::check(tag.as_deref()),
            ReleaseAction::Notes => release::notes(),
            ReleaseAction::Archive {
                target,
                binary,
                out,
            } => release::archive(&target, &binary, &out),
            ReleaseAction::Recipe { commit, out } => release::recipe(commit.as_deref(), &out),
        }),
    }
}
