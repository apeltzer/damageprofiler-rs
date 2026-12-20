//! `report`: the plots and `report.html` of a run of `profile`, drawn again
//! from its summary file `damageprofiler-rs.json`, with other options if
//! wanted. With the options of the run, the files are those that `profile`
//! wrote.

use std::fs;
use std::io::Read as _;
use std::path::PathBuf;
use std::process::ExitCode;

use clap::Args;
use damageprofiler_core::profile::{
    DEFAULT_PLOT_POSITIONS, PLOTS, PlotOptions, REPORT, SummaryError, SummaryFile, default_title,
};

use crate::input::Failure;

/// Options of `report`.
#[derive(Args, Debug)]
pub struct Options {
    /// The summary file of a run of profile, damageprofiler-rs.json, or - for
    /// standard input
    #[arg(short, long, value_name = "FILE")]
    input: PathBuf,

    /// Directory for the plots and the report; it is created if it does not
    /// exist
    #[arg(short, long, value_name = "DIR")]
    outdir: PathBuf,

    /// Write no plots into plots/
    #[arg(long)]
    no_plots: bool,

    /// Write no report.html
    #[arg(long)]
    no_report: bool,

    /// Positions from each end in the damage plot, at most the window of the
    /// run. 25, or the window if it is smaller, unless given
    #[arg(long, value_name = "N", value_parser = clap::value_parser!(u32).range(1..=10_000))]
    plot_positions: Option<u32>,

    /// Top of the frequency axis of the damage plot, to give plots of several
    /// samples the same scale: above 0 and at most 1. Chosen from the data
    /// unless given
    #[arg(long, value_name = "FREQUENCY", value_parser = crate::profile::top_frequency)]
    ymax: Option<f64>,

    /// Title of the plots and the report; the name of the input file of the
    /// run unless given
    #[arg(long, value_name = "TEXT")]
    title: Option<String>,
}

/// The text of the summary file.
fn text_of(options: &Options) -> Result<String, Failure> {
    let name = options.input.to_string_lossy();
    let mut content = String::new();
    let read = if name == "-" {
        std::io::stdin().read_to_string(&mut content)
    } else {
        fs::File::open(&options.input).and_then(|mut file| file.read_to_string(&mut content))
    };
    read.map_err(|error| Failure::input(format!("cannot read {name}: {error}")))?;
    Ok(content)
}

/// The summary file read from its text.
fn summary<'a>(options: &Options, content: &'a str) -> Result<SummaryFile<'a>, Failure> {
    SummaryFile::read(content).map_err(|error| Failure {
        code: match error {
            SummaryError::Version(_) => crate::exit::UNSUPPORTED,
            _ => crate::exit::INPUT,
        },
        message: format!("{}: {error}", options.input.to_string_lossy()),
    })
}

/// Draws what the options ask for. Gives the number of files written and
/// the version of the program that wrote the summary file.
fn run(options: &Options) -> Result<(usize, String), Failure> {
    if options.no_plots && options.no_report {
        return Err(Failure {
            code: crate::exit::USAGE,
            message: "--no-plots and --no-report leave nothing to write".to_owned(),
        });
    }
    let content = text_of(options)?;
    let summary = summary(options, &content)?;
    let window = summary.window();
    let positions = match options.plot_positions {
        Some(positions) if positions > window => {
            return Err(Failure {
                code: crate::exit::USAGE,
                message: format!(
                    "--plot-positions {positions} is more than the {window} positions counted in {}",
                    options.input.display()
                ),
            });
        }
        Some(positions) => positions,
        None => DEFAULT_PLOT_POSITIONS.min(window),
    };
    let title = options
        .title
        .clone()
        .unwrap_or_else(|| default_title(summary.input()));
    let drawing = PlotOptions {
        title: &title,
        positions,
        top: options.ymax,
    };
    let mut written = 0;
    fs::create_dir_all(&options.outdir)
        .and_then(|()| {
            if !options.no_plots {
                let directory = options.outdir.join("plots");
                fs::create_dir_all(&directory)?;
                for (name, svg) in summary.plots(&drawing) {
                    fs::write(directory.join(name), svg)?;
                }
                written += PLOTS.len();
            }
            if !options.no_report {
                fs::write(
                    options.outdir.join(REPORT),
                    summary.html(&drawing, damageprofiler_core::VERSION),
                )?;
                written += 1;
            }
            Ok(())
        })
        .map_err(|error| {
            Failure::input(format!(
                "cannot write to {}: {error}",
                options.outdir.display()
            ))
        })?;
    Ok((written, summary.version().to_owned()))
}

/// Runs the command and gives its exit code.
pub fn main(options: &Options) -> ExitCode {
    match run(options) {
        Ok((written, version)) => {
            eprintln!("{written} files written to {}", options.outdir.display());
            if version != damageprofiler_core::VERSION {
                eprintln!(
                    "  the summary file was written by damageprofiler-rs {version}; the report says so"
                );
            }
            ExitCode::SUCCESS
        }
        Err(failure) => {
            eprintln!("error: {}", failure.message);
            ExitCode::from(failure.code)
        }
    }
}
