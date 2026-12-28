//! What the commands that write reads have in common: where to and in which
//! format, with which header, and what is said of errors.

use std::fs::File;
use std::io::{self, BufWriter};
use std::path::Path;
use std::sync::Arc;

use clap::ValueEnum;
use damageprofiler_core::pass::PassError;
use damageprofiler_core::pool::Threads;
use damageprofiler_core::program::{Program, add_program};
use damageprofiler_core::reference::{IndexedFasta, ReferenceProvider};
use damageprofiler_core::resolve::ReferenceCheck;
use damageprofiler_core::sink::{self, AlignmentWriter, Format, Output};

use crate::exit;
use crate::input::{self, Failure};

/// The formats of `--output-format`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum OutputFormat {
    Sam,
    Bam,
    Cram,
}

/// A wrong command line.
pub fn usage(message: impl Into<String>) -> Failure {
    Failure {
        code: exit::USAGE,
        message: message.into(),
    }
}

/// Whether a path stands for standard input or output.
fn is_stream(path: &Path) -> bool {
    path.as_os_str() == "-"
}

/// The format for `output`, given or told by its name; a usage error if it
/// cannot be told or needs what is not given. `option` is the one that gives
/// the format.
pub fn format(
    output: &Path,
    given: Option<OutputFormat>,
    option: &str,
    has_reference: bool,
) -> Result<Format, Failure> {
    let format = match given {
        Some(OutputFormat::Sam) => Format::Sam,
        Some(OutputFormat::Bam) => Format::Bam,
        Some(OutputFormat::Cram) => Format::Cram,
        None if is_stream(output) => Format::Bam,
        None => Format::of(output).ok_or_else(|| {
            usage(format!(
                "{}: the name does not end with .sam, .bam or .cram; give the format with \
                 {option}",
                output.display()
            ))
        })?,
    };
    if format == Format::Cram && !has_reference {
        return Err(usage("writing CRAM needs --reference"));
    }
    Ok(format)
}

/// The threads for reading and working, and how many pack what is written.
pub fn share(total: u32, format: Option<Format>) -> (Threads, usize) {
    // Packing BAM is about half of the work.
    let total = total as usize;
    let packers = if format == Some(Format::Bam) {
        total / 2
    } else {
        0
    };
    (Threads::new(total - packers), packers)
}

/// The reference, if one was given; an error if it is not that of the input.
pub fn fitting(
    reference: Option<(Arc<IndexedFasta>, ReferenceCheck)>,
) -> Result<Option<Arc<IndexedFasta>>, Failure> {
    let Some((fasta, check)) = reference else {
        return Ok(None);
    };
    if let Some(mismatch) = check.mismatch() {
        return Err(Failure::input(format!(
            "the reference does not fit the input: {mismatch}"
        )));
    }
    if let Some(note) = check.missing_note() {
        eprintln!("note: {note}");
    }
    Ok(Some(fasta))
}

/// Opens a file to write to, which must not be the input.
pub fn create(path: &Path, input: &Path) -> Result<Output, Failure> {
    if is_stream(path) {
        return Ok(Box::new(BufWriter::with_capacity(1 << 16, io::stdout())));
    }
    let input = (!is_stream(input)).then_some(input);
    sink::create(path, input).map_err(|error| Failure::input(error.to_string()))
}

/// Opens the output for reads, with `header`, that of the input, and a line
/// for this program.
pub fn writer(
    path: &Path,
    input: &Path,
    format: Format,
    header: &[u8],
    fasta: Option<Arc<IndexedFasta>>,
    packers: usize,
) -> Result<AlignmentWriter, Failure> {
    let arguments: Vec<String> = std::env::args_os()
        .map(|argument| argument.to_string_lossy().into_owned())
        .collect();
    let header = add_program(
        header,
        &Program {
            name: "damageprofiler-rs".to_owned(),
            version: damageprofiler_core::VERSION.to_owned(),
            command_line: arguments.join(" "),
        },
    );
    AlignmentWriter::new(
        create(path, input)?,
        format,
        &header,
        fasta.map(|fasta| fasta as Arc<dyn ReferenceProvider>),
        packers,
    )
    .map_err(|error| Failure::input(format!("{}: {error}", path.display())))
}

/// Whether two names are the same file.
pub fn same_file(one: &Path, other: &Path) -> bool {
    one == other
        || matches!(
            (one.canonicalize(), other.canonicalize()),
            (Ok(one), Ok(other)) if one == other
        ) && File::open(one).is_ok_and(|file| file.metadata().is_ok_and(|data| data.is_file()))
}

/// Whether two names stand for the same file, which need not exist yet.
pub fn same_place(one: &Path, other: &Path) -> bool {
    let folder = |path: &Path| {
        let path = std::path::absolute(path).ok()?;
        let folder = path.parent()?;
        Some(
            folder
                .canonicalize()
                .unwrap_or_else(|_| folder.to_path_buf()),
        )
    };
    same_file(one, other)
        || (one.file_name().is_some()
            && one.file_name() == other.file_name()
            && folder(one).is_some_and(|one| folder(other) == Some(one)))
}

/// What is said of an error that ended a pass over the input.
pub fn failure(input_name: &str, error: &PassError) -> Failure {
    match error {
        PassError::Read(read) => input::read_failure(input_name, read),
        PassError::Write(_) | PassError::Table(_) => Failure::input(error.to_string()),
        _ => Failure::input(format!("{input_name}: {error}")),
    }
}

/// Says that `MD` tags do not fit the reference, if there are any such.
pub fn warn_of_tags(reads: u64) {
    if reads > 0 {
        eprintln!(
            "  warning: {reads} with an MD tag that gives other bases than the reference; the \
             reference was used. The tags may belong to another reference."
        );
    }
}
