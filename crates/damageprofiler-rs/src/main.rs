//! Command-line entry point of `damageprofiler-rs`.
//!
//! `profile` counts with this tool's own conventions and writes its tables,
//! plots and report. `report` draws the plots and the report again from the
//! summary file of `profile`, and `fit` estimates the damage model from it.
//! `score` gives each read a score for its damage, and `rescale` lowers the
//! qualities of bases that may be damaged. `legacy` takes the command line of
//! the Java DamageProfiler 1.1 and writes its output files. `trim` exists so
//! that the interface can be reviewed; it fails with exit code 3 and names the
//! original tool to use in the meantime, following the rule in `PLAN.md` that
//! nothing is silently ignored.
//!
//! Invoked under the name `damageprofiler`, the program is the `legacy` command.

mod fit;
mod input;
mod legacy;
mod output;
mod profile;
mod report;
mod rescale;
mod score;

use std::path::Path;
use std::process::ExitCode;

use clap::error::ErrorKind;
use clap::{Parser, Subcommand};

/// Exit codes, as defined in `PLAN.md` section 7.
mod exit {
    /// Wrong command line.
    pub const USAGE: u8 = 1;
    /// Missing or unreadable input, malformed record.
    pub const INPUT: u8 = 2;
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
    /// Count damage patterns, fragment lengths, edit distances, identities and base composition
    Profile(Box<profile::Options>),
    /// Run with the command line of the Java DamageProfiler 1.1
    #[command(disable_help_flag = true)]
    Legacy {
        /// Options of DamageProfiler 1.1; `legacy -h` lists them
        #[arg(trailing_var_arg = true, allow_hyphen_values = true, num_args = 0..)]
        arguments: Vec<String>,
    },
    /// Draw the plots and report.html again from the summary file of profile
    Report(Box<report::Options>),
    /// Estimate the parameters of the damage model from the summary file of profile
    Fit(Box<fit::Options>),
    /// Compute post-mortem damage (PMD) scores per read
    Score(Box<score::Options>),
    /// Lower the base qualities of bases that may be damaged
    Rescale(Box<rescale::Options>),
    /// Trim, soft-clip or mask read ends
    Trim,
}

/// Whether the program was started under the name of the Java tool.
fn invoked_as_damageprofiler() -> bool {
    std::env::args_os()
        .next()
        .and_then(|program| Some(Path::new(&program).file_stem()?.to_str()?.to_owned()))
        .is_some_and(|name| name.eq_ignore_ascii_case("damageprofiler"))
}

fn main() -> ExitCode {
    if invoked_as_damageprofiler() {
        let arguments: Vec<String> = std::env::args_os()
            .skip(1)
            .map(|a| a.to_string_lossy().into_owned())
            .collect();
        return legacy::main(&arguments);
    }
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

    // A command that does not exist yet names the tool that does its job today.
    let (name, original) = match &cli.command {
        Command::Legacy { arguments } => return legacy::main(arguments),
        Command::Profile(options) => return profile::main(options),
        Command::Report(options) => return report::main(options),
        Command::Fit(options) => return fit::main(options),
        Command::Score(options) => return score::main(options),
        Command::Rescale(options) => return rescale::main(options),
        Command::Trim => ("trim", "bamUtil trimBam"),
    };
    eprintln!(
        "error: `{name}` is not implemented yet (damageprofiler-rs {}).\n\
         Use {original} until it is; see PLAN.md for the schedule.",
        damageprofiler_core::VERSION
    );
    ExitCode::from(exit::UNSUPPORTED)
}
