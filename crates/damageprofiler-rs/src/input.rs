//! Opening the input and the reference, for both commands.

use std::path::Path;
use std::sync::Arc;

use damageprofiler_core::pool::Threads;
use damageprofiler_core::reference::IndexedFasta;
use damageprofiler_core::resolve::ReferenceCheck;
use damageprofiler_core::source::{
    AlignmentFile, ReadError, RecordSizes, RecordSource, ReferenceProblem,
};

use crate::exit;

/// A run that ends with an error: the message and the exit code.
#[derive(Debug, PartialEq, Eq)]
pub struct Failure {
    /// One of the codes of [`exit`].
    pub code: u8,
    /// What to tell the user, without the leading `error: `.
    pub message: String,
}

impl Failure {
    /// An error in the input: exit code 2.
    pub fn input(message: impl Into<String>) -> Self {
        Self {
            code: exit::INPUT,
            message: message.into(),
        }
    }
}

/// A read error as a failure. The message names the input, and for a CRAM
/// file that lacks its reference the option that gives it. A CRAM file of a
/// version that cannot be read is a valid input and gets the exit code for
/// what is not supported.
pub fn read_failure(input: &str, error: &ReadError) -> Failure {
    let message = match error {
        // This message has the path in it.
        ReadError::Open { .. } => error.to_string(),
        ReadError::Reference {
            problem: ReferenceProblem::NotGiven,
            ..
        } => format!(
            "{input}: {error}. Give the FASTA file that the reads were mapped to with \
             -r/--reference"
        ),
        ReadError::Reference { .. } => format!(
            "{input}: {error}. The file given with -r/--reference has to be the FASTA file \
             that the reads were mapped to"
        ),
        _ => format!("{input}: {error}"),
    };
    let code = match error {
        ReadError::CramVersion { .. } => exit::UNSUPPORTED,
        _ => exit::INPUT,
    };
    Failure { code, message }
}

/// The most threads a run may be given. Far more than help; the limit keeps a
/// mistyped number from starting thousands.
pub const MOST_THREADS: usize = 256;

/// How much more than `profile` the commands do with a read that score it, for
/// [`open`]. Measured to a whole number (`docs/decisions/0037-one-pass.md`).
pub const WORK_OF_SCORING: f64 = 3.0;

/// Opens the alignments, and says how the threads are used for this input.
/// With `stdin`, the name `-` stands for standard input.
///
/// A BAM file has threads of its own that unpack it, as many of the threads
/// as its first records say that unpacking is of the work; a stream, under
/// whatever name, cannot be looked into beforehand and gets a third. SAM
/// text and CRAM have all threads for counting, which for CRAM includes the
/// unpacking. `work` is how many times the work of `profile` on a read the
/// command does, packing the output aside; it changes the speed only.
pub fn open(
    input: &str,
    stdin: bool,
    threads: Threads,
    work: f64,
) -> Result<(AlignmentFile, Threads), Failure> {
    let opened = if stdin && input == "-" {
        AlignmentFile::from_reader_with(std::io::stdin(), threads.unpackers())
            .map(|file| (file, threads))
    } else {
        let sizes = (threads.total() > 1)
            .then(|| RecordSizes::at_the_start_of(input))
            .flatten();
        let threads = match sizes {
            Some(sizes) => {
                let unpacking = sizes.share_of_unpacking();
                threads.unpacking(unpacking / (unpacking + (1.0 - unpacking) * work))
            }
            None => threads,
        };
        AlignmentFile::open_with(input, threads.unpackers()).map(|file| (file, threads))
    };
    let (file, threads) = opened.map_err(|error| read_failure(input, &error))?;
    let threads = if file.has_unpackers() {
        threads
    } else {
        threads.all_counting()
    };
    Ok((file, threads))
}

/// Opens the reference, if one was given, compares it with the header of the
/// input and gives it to the input, which needs it if it is a CRAM file.
pub fn open_reference(
    path: Option<&Path>,
    input: &mut AlignmentFile,
) -> Result<Option<(Arc<IndexedFasta>, ReferenceCheck)>, Failure> {
    let Some(path) = path else {
        return Ok(None);
    };
    let fasta = IndexedFasta::open(path).map_err(|error| Failure::input(error.to_string()))?;
    let check = ReferenceCheck::of(input.header(), &fasta);
    let fasta = Arc::new(fasta);
    input.set_reference(Arc::clone(&fasta) as _);
    Ok(Some((fasta, check)))
}

/// Warns when the input does not end as a complete file does.
pub fn warn_if_cut_off(input: &AlignmentFile) {
    if let Some(sign) = input.sign_of_a_cut() {
        eprintln!(
            "  warning: the input {sign}. It was probably cut off, and reads or parts of the \
             last read may be missing."
        );
    }
}
