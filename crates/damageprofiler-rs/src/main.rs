//! Command-line entry point of `damageprofiler-rs`.
//!
//! This is the scaffold from milestone M0: the commands exist so the interface
//! can be reviewed, but none of them does any work yet. Each one fails with exit
//! code 3 and names the original tool to use in the meantime, following the rule
//! in `PLAN.md` that nothing is silently ignored.

use std::process::ExitCode;

use clap::error::ErrorKind;
use clap::{Parser, Subcommand};

/// Exit codes, as defined in `PLAN.md` section 7.
mod exit {
    /// Wrong command line.
    pub const USAGE: u8 = 1;
    /// A requested feature is not available.
    pub const UNSUPPORTED: u8 = 3;
}

/// Fast damage pattern profiling for ancient DNA.
#[derive(Parser)]
#[command(name = "damageprofiler-rs", version, about, long_about = None)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Count damage patterns, fragment lengths, edit distances and base composition
    Profile,
    /// Run with the command line of the Java DamageProfiler 1.1
    Legacy,
    /// Re-render plots and the HTML report from a results file
    Report,
    /// Estimate damage model parameters
    Fit,
    /// Compute post-mortem damage (PMD) scores per read
    Score,
    /// Rescale base qualities of bases that are likely damaged
    Rescale,
    /// Trim, soft-clip or mask read ends
    Trim,
}

impl Command {
    /// Name of the command and the existing tool that does this job today.
    fn name_and_original(&self) -> (&'static str, &'static str) {
        match self {
            Command::Profile => ("profile", "DamageProfiler 1.1 or mapDamage 2.2.3"),
            Command::Legacy => ("legacy", "DamageProfiler 1.1"),
            Command::Report => ("report", "DamageProfiler 1.1"),
            Command::Fit => ("fit", "mapDamage 2.2.3"),
            Command::Score => ("score", "PMDtools 0.60"),
            Command::Rescale => ("rescale", "mapDamage 2.2.3 (--rescale)"),
            Command::Trim => ("trim", "bamUtil trimBam"),
        }
    }
}

fn main() -> ExitCode {
    let cli = match Cli::try_parse() {
        Ok(cli) => cli,
        Err(err) => {
            // clap exits with 2 on usage errors; this tool reserves 2 for input errors.
            let is_info = matches!(
                err.kind(),
                ErrorKind::DisplayHelp | ErrorKind::DisplayVersion
            );
            // Printing can only fail if the stream is closed; there is nothing left to report then.
            let _ = err.print();
            return if is_info {
                ExitCode::SUCCESS
            } else {
                ExitCode::from(exit::USAGE)
            };
        }
    };

    let (name, original) = cli.command.name_and_original();
    eprintln!(
        "error: `{name}` is not implemented yet (damageprofiler-rs {}).\n\
         Use {original} until it is; see PLAN.md for the schedule.",
        damageprofiler_core::VERSION
    );
    ExitCode::from(exit::UNSUPPORTED)
}
