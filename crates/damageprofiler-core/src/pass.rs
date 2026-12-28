//! What the commands that write reads have in common ([`crate::score`],
//! [`crate::rescale`], [`crate::trim`]): the reference bases of a read or the reason why it
//! has none, and a pass over the input that writes the reads in its order.

use std::fmt;
use std::io::{self, Write};
use std::sync::atomic::{AtomicBool, Ordering};

use crate::pool::{self, Counter, Stop, Threads};
use crate::record::Record;
use crate::reference::ReferenceError;
use crate::resolve::{Origin, ReferenceResolver, ResolveError};
use crate::sink::{AlignmentWriter, WholeRecord, WriteError};
use crate::source::{ReadError, RecordSource};
use crate::view::{AlignedReference, WalkError};

/// Why nothing can be said of a read, which is passed on as it is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Skipped {
    /// It is not mapped.
    Unmapped,
    /// It has no bases or no CIGAR string.
    NoAlignment,
    /// It has no base qualities.
    NoQualities,
    /// Its `MD` tag does not fit it, and there is no reference.
    MdUnusable,
    /// It runs past the end of its reference sequence.
    PastReferenceEnd,
    /// It is not placed on a reference sequence of the header.
    Unplaced,
    /// PMDtools 0.60 leaves it out, or ends with an error at it.
    Pmdtools,
    /// mapDamage 2.2.3 does not rescale it: it is of a pair whose reads do
    /// not face each other on one reference sequence.
    Pair,
}

impl Skipped {
    /// All reasons.
    pub const ALL: [Self; 8] = [
        Self::Unmapped,
        Self::NoAlignment,
        Self::NoQualities,
        Self::MdUnusable,
        Self::PastReferenceEnd,
        Self::Unplaced,
        Self::Pmdtools,
        Self::Pair,
    ];
}

impl fmt::Display for Skipped {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Unmapped => "not mapped",
            Self::NoAlignment => "no bases or no CIGAR string",
            Self::NoQualities => "no base qualities",
            Self::MdUnusable => "an MD tag that does not fit the read",
            Self::PastReferenceEnd => "past the end of the reference sequence",
            Self::Unplaced => "not placed on a reference sequence",
            Self::Pmdtools => {
                "left out by PMDtools: no MD tag or one that does not fit, hard clips, padding, \
                 skipped regions, or fewer than two base qualities"
            }
            Self::Pair => {
                "left out by mapDamage: of a pair whose reads do not face each other on one \
                 reference sequence"
            }
        })
    }
}

/// Why a pass stopped.
#[derive(Debug, thiserror::Error)]
pub enum PassError {
    /// The input could not be read.
    #[error(transparent)]
    Read(#[from] ReadError),
    /// A read has no `MD` tag and no reference was given.
    #[error("read {0}: it has no MD tag; give the reference the reads were aligned to")]
    NoMd(String),
    /// The reference could not be read, or lacks the sequence of a read.
    #[error("read {read}: {source}")]
    Reference {
        /// The name of the read.
        read: String,
        /// What went wrong.
        #[source]
        source: ReferenceError,
    },
    /// A record contradicts itself.
    #[error("read {read}: {source}")]
    Record {
        /// The name of the read.
        read: String,
        /// What went wrong.
        #[source]
        source: WalkError,
    },
    /// The qualities of a read were rescaled before.
    #[error("read {0}: it has an MR tag, so its base qualities have been rescaled already")]
    Rescaled(String),
    /// The reads could not be written.
    #[error(transparent)]
    Write(#[from] WriteError),
    /// The table could not be written.
    #[error("cannot write the table: {0}")]
    Table(io::Error),
    /// Writing failed; the reason is with the writer.
    #[error("writing failed")]
    Stopped,
}

/// What a batch gives: the reads to write and the lines of the table.
#[derive(Default)]
pub(crate) struct Batch {
    pub reads: Vec<WholeRecord>,
    pub lines: Vec<u8>,
}

/// The reference bases under a read by the native rules, or why there are
/// none. An error is one that ends the run.
pub(crate) fn bases_under<'a>(
    resolver: &'a mut ReferenceResolver<'_>,
    record: &Record,
) -> Result<Result<(AlignedReference<'a>, Origin), Skipped>, PassError> {
    match no_alignment(record) {
        Some(reason) => Ok(Err(reason)),
        None if record.qualities.is_empty() => Ok(Err(Skipped::NoQualities)),
        None => aligned_bases(resolver, record),
    }
}

/// Why a read has no aligned bases, if it has none.
pub(crate) fn no_alignment(record: &Record) -> Option<Skipped> {
    if record.flags.is_unmapped() {
        Some(Skipped::Unmapped)
    } else if record.sequence.is_empty() || record.cigar.is_empty() {
        Some(Skipped::NoAlignment)
    } else {
        None
    }
}

/// [`bases_under`] for a read that is known to have aligned bases, with
/// qualities or without.
pub(crate) fn aligned_bases<'a>(
    resolver: &'a mut ReferenceResolver<'_>,
    record: &Record,
) -> Result<Result<(AlignedReference<'a>, Origin), Skipped>, PassError> {
    let read = || record.to_string();
    match resolver.native(record) {
        Ok(found) => Ok(Ok(found)),
        Err(ResolveError::NoMd) => Err(PassError::NoMd(read())),
        Err(ResolveError::Md(_) | ResolveError::Unusable { .. }) => Ok(Err(Skipped::MdUnusable)),
        Err(ResolveError::PastTheEnd { .. }) => Ok(Err(Skipped::PastReferenceEnd)),
        Err(ResolveError::Unplaced) => Ok(Err(Skipped::Unplaced)),
        Err(ResolveError::Reference(source)) => Err(PassError::Reference {
            read: read(),
            source,
        }),
    }
}

/// Sends every record through a counter, and writes what the counters put
/// aside in the order of the input. `reads` and `table` are finished at the
/// end. `stop` is set when nothing more can be written, for the counters to
/// end the run with [`PassError::Stopped`].
pub(crate) fn run<S, C>(
    source: &mut S,
    threads: Threads,
    reads: Option<AlignmentWriter>,
    table: Option<&mut dyn Write>,
    stop: &AtomicBool,
    counter: impl Fn() -> C + Sync,
) -> Result<Vec<C>, PassError>
where
    S: RecordSource + ?Sized,
    C: Counter<Ordered = Batch, Error = PassError>,
{
    run_beside(source, threads, reads, table, stop, counter, |batch| batch)
}

/// [`run`] for counters that put more aside than a [`Batch`]: `batch_of`
/// takes the rest of it, in the order of the input, and gives the batch.
pub(crate) fn run_beside<S, C>(
    source: &mut S,
    threads: Threads,
    mut reads: Option<AlignmentWriter>,
    mut table: Option<&mut dyn Write>,
    stop: &AtomicBool,
    counter: impl Fn() -> C + Sync,
    mut batch_of: impl FnMut(C::Ordered) -> Batch,
) -> Result<Vec<C>, C::Error>
where
    S: RecordSource + ?Sized,
    C: Counter<Error: From<PassError>>,
{
    let mut failed = None;
    let counters = pool::run(source, threads, counter, |ordered| {
        let batch = batch_of(ordered);
        if failed.is_some() {
            return;
        }
        let written = match &mut table {
            Some(table) => table.write_all(&batch.lines).map_err(PassError::Table),
            None => Ok(()),
        }
        .and_then(|()| match &mut reads {
            Some(writer) => batch
                .reads
                .iter()
                .try_for_each(|read| writer.write(read))
                .map_err(PassError::Write),
            None => Ok(()),
        });
        if let Err(error) = written {
            stop.store(true, Ordering::Relaxed);
            failed = Some(error);
        }
    });
    if let Some(error) = failed {
        return Err(error.into());
    }
    let counters = counters.map_err(|stop| match stop {
        Stop::Read(error) => PassError::Read(error).into(),
        Stop::Count(error) => error,
    })?;
    if let Some(writer) = reads {
        writer.finish().map_err(PassError::Write)?;
    }
    if let Some(table) = table {
        table.flush().map_err(PassError::Table)?;
    }
    Ok(counters)
}
