//! Developer tasks for damageprofiler-rs, run as `cargo xtask <task>`.

use std::process::ExitCode;

use clap::{Parser, Subcommand};

mod golden;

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
    /// Run the benchmark manifest
    Bench,
    /// Generate the command reference from the `--help` text
    Docs,
}

fn main() -> ExitCode {
    let unimplemented = |name: &str, issue: &str| {
        eprintln!("error: `cargo xtask {name}` is not implemented yet (issue {issue} in PLAN.md).");
        ExitCode::from(3)
    };
    match Cli::parse().task {
        Task::Golden { check, filter } => match golden::run(check, filter.as_deref()) {
            Ok(()) => ExitCode::SUCCESS,
            Err(err) => {
                eprintln!("error: {err:#}");
                ExitCode::FAILURE
            }
        },
        Task::Bench => unimplemented("bench", "M7-02"),
        Task::Docs => unimplemented("docs", "M8-02"),
    }
}
