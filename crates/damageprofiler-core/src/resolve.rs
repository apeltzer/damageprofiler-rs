//! Finding the reference bases under a record.
//!
//! An [`AlignmentView`](crate::view::AlignmentView) is handed the reference
//! bases under the alignment and does no lookup of its own. This module
//! produces them, from the `MD` tag or from a [`ReferenceProvider`], under one
//! of two sets of rules: those of DamageProfiler 1.1 and those of the native
//! mode.

use std::ops::Range;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, OnceLock};

use crate::md::{MdError, MdFit, htsjdk_md, reference_from_md};
use crate::record::{CigarKind, Record};
use crate::reference::{ReferenceError, ReferenceProvider};
use crate::source::Header;
use crate::view::AlignedReference;

/// Where the reference bases of a record came from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Origin {
    /// From the record's `MD` tag.
    Md(MdFit),
    /// From the reference sequence, because the record has no `MD` tag.
    Reference,
    /// From the reference sequence, because the record's `MD` tag is unusable.
    ReferenceAfterMd(MdError),
    /// From the reference sequence, although the record's `MD` tag is usable,
    /// because a reference was given (native rules). `differs` says whether
    /// the tag gives other bases than the reference, case aside.
    ReferenceOverMd {
        /// The bases of the tag are not those of the reference.
        differs: bool,
    },
}

/// Why no reference bases could be found for a record.
#[derive(Debug, thiserror::Error)]
pub enum ResolveError {
    /// The record has no `MD` tag and no reference was given.
    ///
    /// DamageProfiler 1.1 stops with exit code 1 here.
    #[error("the read has no MD tag and no reference was given")]
    NoMd,
    /// The record's `MD` tag is unusable and no reference was given.
    ///
    /// DamageProfiler 1.1 stops with exit code 1 here.
    #[error("{0}, and no reference was given to compute it from")]
    Md(#[source] MdError),
    /// The reference was consulted and still gave nothing usable.
    ///
    /// DamageProfiler 1.1 warns and skips the read. It gets here when the read
    /// runs past the end of its reference sequence, or when a mismatch or a
    /// deletion falls on a reference character other than `A`, `C`, `G`, `T`, `N`.
    #[error("the reference does not yield usable bases for the read: {computed}")]
    Unusable {
        /// What was wrong with the record's own `MD` tag, if it had one.
        md: Option<MdError>,
        /// What was wrong with the tag computed from the reference.
        computed: MdError,
    },
    /// The alignment runs past the end of its reference sequence.
    #[error("the alignment ends at {end}, past the end of its reference sequence ({length})")]
    PastTheEnd {
        /// 0-based end of the alignment, exclusive.
        end: u64,
        /// Length of the reference sequence.
        length: u64,
    },
    /// The record is not placed on a reference sequence of the header.
    #[error("the read is not placed on a reference sequence of the header")]
    Unplaced,
    /// The reference itself failed.
    #[error(transparent)]
    Reference(#[from] ReferenceError),
}

/// How the reference sequences of an input's header compare with a reference.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ReferenceCheck {
    /// Number of sequences in the header.
    pub in_header: usize,
    /// Sequences of the header that the reference has, with the same length.
    pub matching: usize,
    /// Sequences of the header that the reference does not have, in header order.
    pub missing: Vec<String>,
    /// Sequences that both have with different lengths: name, length in the
    /// header, length in the reference.
    pub different: Vec<(String, u64, u64)>,
}

impl ReferenceCheck {
    /// Compares by name and length. No sequence is read.
    pub fn of(header: &Header, reference: &dyn ReferenceProvider) -> Self {
        let mut check = Self {
            in_header: header.references.len(),
            ..Self::default()
        };
        for info in &header.references {
            let name = || String::from_utf8_lossy(&info.name).into_owned();
            match reference.length(&info.name) {
                Some(length) if length == info.length => check.matching += 1,
                Some(length) => check.different.push((name(), info.length, length)),
                None => check.missing.push(name()),
            }
        }
        check
    }

    /// Why this reference cannot be the one the reads were aligned to, if that
    /// is certain: a sequence has another length, or the reference has none of
    /// the header's sequences.
    pub fn mismatch(&self) -> Option<String> {
        if let Some((name, in_header, in_reference)) = self.different.first() {
            let more = match self.different.len() - 1 {
                0 => String::new(),
                n => format!(", and {n} more sequences differ"),
            };
            return Some(format!(
                "sequence {name} has {in_header} bases according to the header of the input and \
                 {in_reference} in the reference{more}"
            ));
        }
        (self.in_header > 0 && self.missing.len() == self.in_header).then(|| {
            format!(
                "the reference has none of the {} sequences of the input's header (the first is {})",
                self.in_header, self.missing[0]
            )
        })
    }

    /// What to tell the user when only some sequences are missing.
    pub fn missing_note(&self) -> Option<String> {
        (!self.missing.is_empty() && self.missing.len() < self.in_header).then(|| {
            format!(
                "{} of the {} sequences of the input's header are not in the reference (the first \
                 is {}); reads on them need an MD tag",
                self.missing.len(),
                self.in_header,
                self.missing[0]
            )
        })
    }
}

/// Produces the [`AlignedReference`] of one record after the other.
///
/// It keeps the reference sequence it used last, so records sorted by position
/// cost one lookup per sequence, and reuses its buffers. Once a record lies
/// on a sequence that comes before the one of the record before it in the
/// header, the input is not sorted by position, and the native rules then
/// read only the bases around each record from the reference instead of its
/// whole sequence.
pub struct ReferenceResolver<'a> {
    header: &'a Header,
    provider: Option<&'a dyn ReferenceProvider>,
    contig: Option<(u32, Arc<[u8]>)>,
    /// The bases around the record at hand, for input not sorted by position:
    /// the sequence, where on it they start, and the bases.
    piece: Option<(u32, u64)>,
    piece_bases: Vec<u8>,
    /// Whether the bases at hand are in `piece_bases` rather than `contig`.
    using_piece: bool,
    /// The sequence of the record that was placed last.
    last: Option<u32>,
    unsorted: bool,
    /// Flanking bases wanted on each side, by the native rules.
    around: u32,
    compositions: Option<&'a Compositions>,
    bases: Vec<u8>,
    /// The bases of a record's `MD` tag, while those of the reference are
    /// compared with them.
    tagged: Vec<u8>,
    md: Vec<u8>,
}

impl std::fmt::Debug for ReferenceResolver<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ReferenceResolver")
            .field("has_reference", &self.provider.is_some())
            .finish_non_exhaustive()
    }
}

impl<'a> ReferenceResolver<'a> {
    /// A resolver for records of a file with this header. Without a `provider`
    /// only `MD` tags can be used.
    pub fn new(header: &'a Header, provider: Option<&'a dyn ReferenceProvider>) -> Self {
        Self {
            header,
            provider,
            contig: None,
            piece: None,
            piece_bases: Vec::new(),
            using_piece: false,
            last: None,
            unsorted: false,
            around: 0,
            compositions: None,
            bases: Vec::new(),
            tagged: Vec::new(),
            md: Vec::new(),
        }
    }

    /// Up to `around` bases on each side of every alignment, by the native
    /// rules, in [`AlignedReference::left`] and [`AlignedReference::right`],
    /// if there is a reference.
    #[must_use]
    pub const fn with_flanks(mut self, around: u32) -> Self {
        self.around = around;
        self
    }

    /// Counts the bases of every sequence that is read whole, by the native
    /// rules, into `compositions`.
    #[must_use]
    pub const fn with_compositions(mut self, compositions: &'a Compositions) -> Self {
        self.compositions = Some(compositions);
        self
    }

    /// Whether a record was seen on a sequence before the one of the record
    /// placed before it, so that the input is not sorted by position.
    pub const fn is_unsorted(&self) -> bool {
        self.unsorted
    }

    /// Makes the reference sequence that the record is aligned to the one at
    /// hand, in `self.contig`, and gives the start of the record on it.
    ///
    /// The sequence is not handed out as another owner of it: the count of
    /// its owners is shared by all threads, and with sixteen of them changing
    /// it twice for every read, a run on a CRAM file took 0.41 s instead of
    /// 0.29 s (`docs/decisions/0007-speed.md`).
    fn place(&mut self, record: &Record) -> Result<u64, ResolveError> {
        let provider = self.provider.expect("only called with a provider");
        let (Some(id), Some(position)) = (record.reference_id, record.position) else {
            return Err(ResolveError::Unplaced);
        };
        if !matches!(&self.contig, Some((cached, _)) if *cached == id) {
            let info = self
                .header
                .reference(Some(id))
                .ok_or(ResolveError::Unplaced)?;
            // Let go of the previous sequence before the next one is read.
            self.contig = None;
            self.contig = Some((id, provider.sequence(&info.name)?));
        }
        self.using_piece = false;
        Ok(position)
    }

    /// The length of a sequence of the header in the reference.
    fn length_of(&self, id: u32) -> Result<u64, ResolveError> {
        let provider = self.provider.expect("only called with a provider");
        let info = self
            .header
            .reference(Some(id))
            .ok_or(ResolveError::Unplaced)?;
        provider.length(&info.name).ok_or_else(|| {
            ResolveError::Reference(ReferenceError::UnknownSequence(
                String::from_utf8_lossy(&info.name).into_owned(),
            ))
        })
    }

    /// Makes the bases `start..end` of sequence `id` the ones at hand: the
    /// whole sequence while the input looks sorted by position, otherwise
    /// only those.
    fn hold(&mut self, id: u32, start: u64, end: u64) -> Result<(), ResolveError> {
        if matches!(&self.contig, Some((held, _)) if *held == id) {
            self.using_piece = false;
            return Ok(());
        }
        if let Some((held, from)) = self.piece
            && held == id
            && from <= start
            && end <= from + self.piece_bases.len() as u64
        {
            self.using_piece = true;
            return Ok(());
        }
        if self.last.is_some_and(|last| id < last) {
            self.unsorted = true;
        }
        self.last = Some(id);
        let provider = self.provider.expect("only called with a provider");
        let name = &self
            .header
            .reference(Some(id))
            .ok_or(ResolveError::Unplaced)?
            .name;
        if self.unsorted {
            self.piece = None;
            self.piece_bases.clear();
            provider.region(name, start, end, &mut self.piece_bases)?;
            self.piece = Some((id, start));
            self.using_piece = true;
        } else {
            // Let go of the previous sequence before the next one is read.
            self.contig = None;
            let sequence = provider.sequence(name)?;
            if let Some(compositions) = self.compositions {
                compositions.count(id, &sequence);
            }
            self.contig = Some((id, sequence));
            self.using_piece = false;
        }
        Ok(())
    }

    /// The bases at hand and where on their sequence they start.
    fn held(&self) -> (&[u8], u64) {
        held(
            &self.contig,
            self.piece,
            &self.piece_bases,
            self.using_piece,
        )
    }

    /// Makes the flanking bases of a record the ones at hand and says where
    /// they are in them, left and right, for a record whose bases came from
    /// its `MD` tag. Nothing if the record is not placed or the reference does
    /// not have its sequence.
    fn flanks_of(&mut self, record: &Record) -> Result<Option<[Range<usize>; 2]>, ResolveError> {
        let (Some(id), Some(position)) = (record.reference_id, record.position) else {
            return Ok(None);
        };
        let length = match self.length_of(id) {
            Ok(length) => length,
            Err(
                ResolveError::Unplaced
                | ResolveError::Reference(ReferenceError::UnknownSequence(_)),
            ) => {
                return Ok(None);
            }
            Err(error) => return Err(error),
        };
        // An alignment past the end of the sequence gets what there is next
        // to it: the bases before it if it begins within the sequence or
        // right after it, and none after it.
        let start = position.min(length);
        let end = (position + record.reference_span()).min(length);
        let around = u64::from(self.around);
        let from = if position > length {
            start
        } else {
            start.saturating_sub(around)
        };
        let to = (end + around).min(length);
        self.hold(id, from, to)?;
        let (_, offset) = self.held();
        let at = |x: u64| (x - offset) as usize;
        Ok(Some([at(from)..at(start), at(end)..at(to)]))
    }

    /// The pseudo-reference DamageProfiler 1.1 works with.
    ///
    /// * With a usable `MD` tag, the bases come from it and the reference is not
    ///   consulted, even when one was given.
    /// * Without one, an `MD` tag is computed from the reference by htsjdk's
    ///   rules ([`htsjdk_md`]) and used in the same way. Reference characters
    ///   therefore only show where the read differs from them.
    ///
    /// The errors say what the Java tool does in each case; acting on that is
    /// the caller's business.
    pub fn htsjdk(
        &mut self,
        record: &Record,
    ) -> Result<(AlignedReference<'_>, Origin), ResolveError> {
        let own = match &record.md {
            Some(md) => {
                match reference_from_md(&record.cigar, &record.sequence, md, &mut self.bases) {
                    Ok(fit) => return Ok((AlignedReference::new(&self.bases), Origin::Md(fit))),
                    Err(error) => Some(error),
                }
            }
            None => None,
        };
        if self.provider.is_none() {
            return Err(own.map_or(ResolveError::NoMd, ResolveError::Md));
        }
        let position = self.place(record)?;
        let contig: &[u8] = match &self.contig {
            Some((_, contig)) => contig,
            None => unreachable!("a sequence was just put there"),
        };
        htsjdk_md(
            &record.cigar,
            &record.sequence,
            position,
            contig,
            &mut self.md,
        );
        match reference_from_md(&record.cigar, &record.sequence, &self.md, &mut self.bases) {
            Ok(_) => {
                let origin = own.map_or(Origin::Reference, Origin::ReferenceAfterMd);
                Ok((AlignedReference::new(&self.bases), origin))
            }
            Err(computed) => Err(ResolveError::Unusable { md: own, computed }),
        }
    }

    /// The reference bases for the native mode.
    ///
    /// * With a reference that has the record's sequence and reaches to the
    ///   end of its alignment, the bases are cut from it as stored, together
    ///   with the base before and the base after the alignment where there is
    ///   one, also when the record has a usable `MD` tag. The tag is then
    ///   compared with the reference, and [`Origin::ReferenceOverMd`] says
    ///   whether it gives other bases. The reference wins because it was
    ///   given for that: a tag that differs belongs to another reference, or
    ///   is wrong.
    /// * Otherwise, with a usable `MD` tag, the bases come from it. The bases
    ///   before and after the alignment, for the context of the bases at its
    ///   edges, come from the reference with the flanks below where it has
    ///   them, and are unknown without.
    ///
    /// Either way, with [`with_flanks`](Self::with_flanks) and a reference,
    /// up to that many bases on each side of the alignment are cut from the
    /// reference as `left` and `right`.
    pub fn native(
        &mut self,
        record: &Record,
    ) -> Result<(AlignedReference<'_>, Origin), ResolveError> {
        let own = record
            .md
            .as_ref()
            .map(|md| reference_from_md(&record.cigar, &record.sequence, md, &mut self.tagged));
        if self.provider.is_none() {
            return match own {
                Some(Ok(fit)) => {
                    std::mem::swap(&mut self.bases, &mut self.tagged);
                    Ok((AlignedReference::new(&self.bases), Origin::Md(fit)))
                }
                Some(Err(error)) => Err(ResolveError::Md(error)),
                None => Err(ResolveError::NoMd),
            };
        }
        let placed = match (record.reference_id, record.position) {
            (Some(id), Some(position)) => Some((id, position)),
            _ => None,
        };
        // Where the reference can give the bases: the sequence is in it and
        // the alignment ends within it.
        let covered = match placed {
            Some((id, position)) => match self.length_of(id) {
                Ok(length) => {
                    let end = position + record.reference_span();
                    if end <= length {
                        Some((id, position, end, length))
                    } else if matches!(own, Some(Ok(_))) {
                        None
                    } else {
                        return Err(ResolveError::PastTheEnd { end, length });
                    }
                }
                Err(
                    error @ (ResolveError::Unplaced
                    | ResolveError::Reference(ReferenceError::UnknownSequence(_))),
                ) => {
                    if matches!(own, Some(Ok(_))) {
                        None
                    } else {
                        return Err(error);
                    }
                }
                Err(error) => return Err(error),
            },
            None if matches!(own, Some(Ok(_))) => None,
            None => return Err(ResolveError::Unplaced),
        };
        let Some((id, position, end, length)) = covered else {
            // The tag gives the bases, the reference what it has next to them.
            let Some(Ok(fit)) = own else {
                unreachable!("only a usable tag gets here")
            };
            std::mem::swap(&mut self.bases, &mut self.tagged);
            let flanks = if self.around > 0 {
                self.flanks_of(record)?
            } else {
                None
            };
            let (held, _) = self.held();
            let (left, right) = flanks.map_or((&[][..], &[][..]), |[left, right]| {
                (&held[left], &held[right])
            });
            let reference = AlignedReference {
                before: left.last().copied(),
                after: right.first().copied(),
                left,
                right,
                ..AlignedReference::new(&self.bases)
            };
            return Ok((reference, Origin::Md(fit)));
        };
        // One base on each side at least, for the context of the bases at
        // the edges.
        let around = u64::from(self.around);
        let wing = around.max(1);
        self.hold(id, position.saturating_sub(wing), (end + wing).min(length))?;
        let (held, offset) = held(
            &self.contig,
            self.piece,
            &self.piece_bases,
            self.using_piece,
        );
        let at = |x: u64| (x - offset) as usize;
        self.bases.clear();
        let mut on = position;
        for op in &record.cigar {
            let len = u64::from(op.len);
            if op.kind == CigarKind::Skip {
                on += len;
            } else if op.kind.consumes_reference() {
                self.bases.extend_from_slice(&held[at(on)..at(on + len)]);
                on += len;
            }
        }
        let origin = match own {
            None => Origin::Reference,
            Some(Err(error)) => Origin::ReferenceAfterMd(error),
            Some(Ok(_)) => Origin::ReferenceOverMd {
                differs: !self.tagged.eq_ignore_ascii_case(&self.bases),
            },
        };
        let reference = AlignedReference {
            bases: &self.bases,
            before: position.checked_sub(1).map(|i| held[at(i)]),
            after: (end < length).then(|| held[at(end)]),
            left: &held[at(position.saturating_sub(around))..at(position)],
            right: &held[at(end)..at((end + around).min(length))],
        };
        Ok((reference, origin))
    }
}

/// [`ReferenceResolver::held`] of its fields, so that the others can be
/// changed while the bases are borrowed.
fn held<'b>(
    contig: &'b Option<(u32, Arc<[u8]>)>,
    piece: Option<(u32, u64)>,
    piece_bases: &'b [u8],
    using_piece: bool,
) -> (&'b [u8], u64) {
    if using_piece {
        (piece_bases, piece.map_or(0, |(_, from)| from))
    } else {
        (contig.as_ref().map_or(&[][..], |(_, contig)| contig), 0)
    }
}

/// The bases of the reference sequences that were read whole, counted once
/// each, whichever thread read them.
#[derive(Debug, Default)]
pub struct Compositions(Vec<(AtomicBool, OnceLock<Composition>)>);

/// How many bases of a sequence are `A`, `C`, `G`, `T` and something else,
/// whatever their case.
pub type Composition = [u64; 5];

impl Compositions {
    /// Room for the sequences of a header with `sequences` of them.
    pub fn new(sequences: usize) -> Self {
        Self(
            (0..sequences)
                .map(|_| (AtomicBool::new(false), OnceLock::new()))
                .collect(),
        )
    }

    /// Counts the bases of sequence `id`, unless another caller counts or
    /// has counted them. A caller that finds them taken goes on at once and
    /// does not wait for the count.
    pub fn count(&self, id: u32, sequence: &[u8]) {
        if let Some((taken, counted)) = self.0.get(id as usize)
            && !taken.swap(true, Ordering::Relaxed)
        {
            let _ = counted.set(composition(sequence));
        }
    }

    /// The bases of sequence `id`, if they have been counted. Ask once
    /// every caller of [`count`](Self::count) has returned.
    pub fn get(&self, id: u32) -> Option<Composition> {
        self.0.get(id as usize)?.1.get().copied()
    }
}

/// Counts the bases of a sequence: `A`, `C`, `G`, `T` in either case, and all
/// others together.
pub fn composition(sequence: &[u8]) -> Composition {
    // Four tables, so that a run of one base does not wait for its own count.
    let mut tables = [[0u64; 256]; 4];
    let (chunks, rest) = sequence.as_chunks::<4>();
    for chunk in chunks {
        for (table, &base) in tables.iter_mut().zip(chunk) {
            table[usize::from(base)] += 1;
        }
    }
    for &base in rest {
        tables[0][usize::from(base)] += 1;
    }
    let of = |base: u8| -> u64 {
        tables
            .iter()
            .map(|table| table[usize::from(base)] + table[usize::from(base.to_ascii_lowercase())])
            .sum()
    };
    let [a, c, g, t] = [of(b'A'), of(b'C'), of(b'G'), of(b'T')];
    [a, c, g, t, sequence.len() as u64 - a - c - g - t]
}

#[cfg(test)]
mod tests {
    use std::sync::atomic::{AtomicUsize, Ordering};

    use super::*;
    use crate::record::{Flags, parse_cigar};
    use crate::reference::MemoryReference;
    use crate::source::ReferenceInfo;

    //                    0123456789012345
    const CHR1: &[u8] = b"ACGTacgtNRACGTAC";

    fn header() -> Header {
        let reference = |name: &[u8], length| ReferenceInfo {
            name: name.to_vec(),
            length,
        };
        Header {
            references: vec![reference(b"chr1", 16), reference(b"chr2", 8)],
            read_groups: Vec::new(),
        }
    }

    fn memory() -> MemoryReference {
        let mut memory = MemoryReference::new();
        memory.insert(b"chr1", CHR1);
        memory
    }

    #[test]
    fn a_reference_is_compared_with_the_header_by_name_and_length() {
        // The header has chr1 with 16 bases and chr2 with 8.
        let fits = ReferenceCheck::of(&header(), &memory());
        assert_eq!((fits.in_header, fits.matching), (2, 1));
        assert_eq!(fits.missing, ["chr2"]);
        assert_eq!(fits.mismatch(), None);
        assert!(
            fits.missing_note()
                .is_some_and(|note| note.starts_with("1 of the 2 "))
        );

        let mut both = memory();
        both.insert(b"chr2", b"ACGTACGT");
        let whole = ReferenceCheck::of(&header(), &both);
        assert_eq!(
            (whole.matching, whole.mismatch(), whole.missing_note()),
            (2, None, None)
        );

        let mut longer = MemoryReference::new();
        longer.insert(b"chr1", b"ACGTACGTACGTACGTAC");
        let different = ReferenceCheck::of(&header(), &longer);
        assert_eq!(different.different, [("chr1".to_owned(), 16, 18)]);
        assert!(
            different
                .mismatch()
                .is_some_and(|why| why.contains("16 bases") && why.contains("18 in"))
        );

        let mut other = MemoryReference::new();
        other.insert(b"chrM", b"ACGT");
        let none = ReferenceCheck::of(&header(), &other);
        assert!(
            none.mismatch()
                .is_some_and(|why| why.contains("none of the 2 sequences"))
        );
        assert_eq!(none.missing_note(), None);

        // A header without sequences says nothing about the reference.
        let empty = ReferenceCheck::of(&Header::default(), &other);
        assert_eq!((empty.mismatch(), empty.missing_note()), (None, None));
    }

    fn record(position: u64, cigar: &str, sequence: &str, md: Option<&str>) -> Record {
        Record {
            name: b"read".to_vec(),
            flags: Flags(0),
            reference_id: Some(0),
            position: Some(position),
            cigar: parse_cigar(cigar.as_bytes()).unwrap(),
            sequence: sequence.as_bytes().to_vec(),
            md: md.map(|md| md.as_bytes().to_vec()),
            ..Record::default()
        }
    }

    fn text(reference: &AlignedReference<'_>) -> (String, Option<char>, Option<char>) {
        (
            String::from_utf8(reference.bases.to_vec()).unwrap(),
            reference.before.map(char::from),
            reference.after.map(char::from),
        )
    }

    #[test]
    fn a_usable_md_tag_needs_no_reference() {
        let header = header();
        let mut resolver = ReferenceResolver::new(&header, None);
        for resolve in [ReferenceResolver::htsjdk, ReferenceResolver::native] {
            let read = record(0, "4M", "ACGT", Some("2T1"));
            let (reference, origin) = resolve(&mut resolver, &read).unwrap();
            assert_eq!(text(&reference), ("ACTT".into(), None, None));
            assert_eq!(origin, Origin::Md(MdFit::Exact));

            let read = record(0, "4M", "ACGT", Some("9"));
            let (_, origin) = resolve(&mut resolver, &read).unwrap();
            assert_eq!(origin, Origin::Md(MdFit::Longer));
        }
    }

    #[test]
    fn a_reference_wins_over_a_usable_tag_by_the_native_rules_only() {
        let header = header();
        let memory = memory();
        let mut resolver = ReferenceResolver::new(&header, Some(&memory));
        // The tag claims a T where chr1 has a G.
        let read = record(0, "4M", "ACGT", Some("2T1"));
        let (reference, origin) = resolver.htsjdk(&read).unwrap();
        assert_eq!(reference.bases, b"ACTT");
        assert_eq!(origin, Origin::Md(MdFit::Exact));
        let (reference, origin) = resolver.native(&read).unwrap();
        assert_eq!(text(&reference), ("ACGT".into(), None, Some('a')));
        assert_eq!(origin, Origin::ReferenceOverMd { differs: true });
        // A tag that agrees, also with soft-masked bases of the reference.
        for (position, bases) in [(0, "ACGT"), (4, "acgt")] {
            let (reference, origin) = resolver
                .native(&record(position, "4M", "ACGT", Some("4")))
                .unwrap();
            assert_eq!(text(&reference).0, bases);
            assert_eq!(origin, Origin::ReferenceOverMd { differs: false });
        }
        // A deletion that the tag gives wrong.
        let (_, origin) = resolver
            .native(&record(0, "1M2D1M", "AT", Some("1^GG1")))
            .unwrap();
        assert_eq!(origin, Origin::ReferenceOverMd { differs: true });
        // Without a reference, the tag gives the bases.
        let mut resolver = ReferenceResolver::new(&header, None);
        let (reference, origin) = resolver.native(&read).unwrap();
        assert_eq!(text(&reference), ("ACTT".into(), None, None));
        assert_eq!(origin, Origin::Md(MdFit::Exact));
    }

    #[test]
    fn without_a_reference_a_missing_or_bad_tag_is_an_error() {
        let header = header();
        let mut resolver = ReferenceResolver::new(&header, None);
        for resolve in [ReferenceResolver::htsjdk, ReferenceResolver::native] {
            let missing = resolve(&mut resolver, &record(0, "4M", "ACGT", None)).unwrap_err();
            assert!(matches!(missing, ResolveError::NoMd), "{missing}");
            let bad = resolve(&mut resolver, &record(0, "4M", "ACGT", Some("2"))).unwrap_err();
            assert!(matches!(bad, ResolveError::Md(MdError::TooShort)), "{bad}");
        }
    }

    #[test]
    fn htsjdk_rules_show_reference_characters_only_at_differences() {
        let header = header();
        let memory = memory();
        let mut resolver = ReferenceResolver::new(&header, Some(&memory));
        // Over the lowercase stretch: three matches and one mismatch (g against T).
        let read = record(4, "4M", "ACTT", None);
        let (reference, origin) = resolver.htsjdk(&read).unwrap();
        assert_eq!(text(&reference), ("ACgT".into(), None, None));
        assert_eq!(origin, Origin::Reference);

        let read = record(4, "4M", "ACTT", Some("1"));
        let (reference, origin) = resolver.htsjdk(&read).unwrap();
        assert_eq!(reference.bases, b"ACgT");
        assert_eq!(origin, Origin::ReferenceAfterMd(MdError::TooShort));
    }

    #[test]
    fn htsjdk_rules_give_up_on_ambiguity_codes_and_the_sequence_end() {
        let header = header();
        let memory = memory();
        let mut resolver = ReferenceResolver::new(&header, Some(&memory));
        // A against R at position 9.
        let ambiguous = resolver.htsjdk(&record(8, "4M", "NAAC", None)).unwrap_err();
        assert!(
            matches!(
                ambiguous,
                ResolveError::Unusable {
                    md: None,
                    computed: MdError::Syntax(1)
                }
            ),
            "{ambiguous}"
        );
        // R against R is a match.
        assert!(resolver.htsjdk(&record(8, "4M", "NRAC", None)).is_ok());

        let past = resolver
            .htsjdk(&record(14, "4M", "ACGT", Some("x")))
            .unwrap_err();
        assert!(
            matches!(
                past,
                ResolveError::Unusable {
                    md: Some(MdError::Syntax(0)),
                    computed: MdError::TooShort
                }
            ),
            "{past}"
        );
    }

    #[test]
    fn native_rules_cut_the_reference_as_stored_with_its_neighbours() {
        let header = header();
        let memory = memory();
        let mut resolver = ReferenceResolver::new(&header, Some(&memory));

        let (reference, origin) = resolver.native(&record(4, "4M", "ACTT", None)).unwrap();
        assert_eq!(text(&reference), ("acgt".into(), Some('T'), Some('N')));
        assert_eq!(origin, Origin::Reference);

        // Deleted bases are part of it, skipped ones and clips are not:
        // CG, then Ta deleted, c, gtN skipped, RA, an insertion, C.
        let read = record(1, "2S2M2D1M3N2M1I1M2H", "TTCGATACA", None);
        let (reference, _) = resolver.native(&read).unwrap();
        assert_eq!(text(&reference), ("CGTacRAC".into(), Some('A'), Some('G')));

        let (reference, _) = resolver
            .native(&record(0, "16M", "ACGTACGTACGTACGT", None))
            .unwrap();
        assert_eq!(
            text(&reference),
            (String::from_utf8(CHR1.to_vec()).unwrap(), None, None)
        );

        let (reference, origin) = resolver.native(&record(0, "2M", "AC", Some("1^"))).unwrap();
        assert_eq!(text(&reference), ("AC".into(), None, Some('G')));
        assert_eq!(origin, Origin::ReferenceAfterMd(MdError::Syntax(1)));
    }

    #[test]
    fn native_rules_refuse_an_alignment_past_the_end() {
        let header = header();
        let memory = memory();
        let mut resolver = ReferenceResolver::new(&header, Some(&memory));
        let error = resolver
            .native(&record(14, "4M", "ACGT", None))
            .unwrap_err();
        assert!(
            matches!(
                error,
                ResolveError::PastTheEnd {
                    end: 18,
                    length: 16
                }
            ),
            "{error}"
        );
        let error = resolver
            .native(&record(10, "2M10N2M", "ACGT", None))
            .unwrap_err();
        assert!(
            matches!(
                error,
                ResolveError::PastTheEnd {
                    end: 24,
                    length: 16
                }
            ),
            "{error}"
        );
    }

    #[test]
    fn records_must_be_placed_on_a_known_sequence() {
        let header = header();
        let memory = memory();
        let mut resolver = ReferenceResolver::new(&header, Some(&memory));
        for resolve in [ReferenceResolver::htsjdk, ReferenceResolver::native] {
            let mut read = record(0, "4M", "ACGT", None);
            read.reference_id = None;
            assert!(matches!(
                resolve(&mut resolver, &read),
                Err(ResolveError::Unplaced)
            ));
            read.reference_id = Some(7);
            assert!(matches!(
                resolve(&mut resolver, &read),
                Err(ResolveError::Unplaced)
            ));
            read.reference_id = Some(0);
            read.position = None;
            assert!(matches!(
                resolve(&mut resolver, &read),
                Err(ResolveError::Unplaced)
            ));
            // chr2 is in the header but not in the reference.
            read.position = Some(0);
            read.reference_id = Some(1);
            let error = resolve(&mut resolver, &read).unwrap_err();
            assert_eq!(
                error.to_string(),
                "the reference has no sequence named chr2"
            );
        }
    }

    /// Counts whole sequences and regions read.
    struct Counting(MemoryReference, AtomicUsize, AtomicUsize);

    impl Counting {
        fn new(memory: MemoryReference) -> Self {
            Self(memory, AtomicUsize::new(0), AtomicUsize::new(0))
        }

        fn reads(&self) -> (usize, usize) {
            (
                self.1.load(Ordering::Relaxed),
                self.2.load(Ordering::Relaxed),
            )
        }
    }

    impl ReferenceProvider for Counting {
        fn sequence(&self, name: &[u8]) -> Result<Arc<[u8]>, ReferenceError> {
            self.1.fetch_add(1, Ordering::Relaxed);
            self.0.sequence(name)
        }

        fn length(&self, name: &[u8]) -> Option<u64> {
            self.0.length(name)
        }

        fn region(
            &self,
            name: &[u8],
            start: u64,
            end: u64,
            out: &mut Vec<u8>,
        ) -> Result<(), ReferenceError> {
            self.2.fetch_add(1, Ordering::Relaxed);
            self.0.region(name, start, end, out)
        }
    }

    fn both() -> MemoryReference {
        let mut memory = memory();
        memory.insert(b"chr2", b"TTTTTTTT");
        memory
    }

    fn on(id: u32) -> Record {
        Record {
            reference_id: Some(id),
            ..record(0, "4M", "ACGT", None)
        }
    }

    #[test]
    fn a_sequence_is_looked_up_once_for_consecutive_reads() {
        let header = header();
        let counting = Counting::new(both());
        let mut resolver = ReferenceResolver::new(&header, Some(&counting));
        for id in [0, 0, 0, 1, 1, 0] {
            resolver.htsjdk(&on(id)).unwrap();
        }
        assert_eq!(counting.reads(), (3, 0));

        let counting = Counting::new(both());
        let mut resolver = ReferenceResolver::new(&header, Some(&counting)).with_flanks(10);
        for id in [0, 0, 0, 1, 1] {
            resolver.native(&on(id)).unwrap();
        }
        assert_eq!(counting.reads(), (2, 0));
        assert!(!resolver.is_unsorted());
    }

    /// Bases, neighbours and flanks as text.
    fn flanked(reference: &AlignedReference<'_>) -> [String; 3] {
        let text = |bases: &[u8]| String::from_utf8(bases.to_vec()).unwrap();
        [
            text(reference.left),
            text(reference.bases),
            text(reference.right),
        ]
    }

    #[test]
    fn flanks_come_from_the_reference_whatever_gave_the_bases() {
        //                    0123456789012345
        // const CHR1: &[u8] = b"ACGTacgtNRACGTAC";
        let header = header();
        let memory = memory();
        let mut resolver = ReferenceResolver::new(&header, Some(&memory)).with_flanks(3);
        for md in [None, Some("4")] {
            let (reference, _) = resolver.native(&record(4, "4M", "ACGT", md)).unwrap();
            assert_eq!(flanked(&reference), ["CGT", "acgt", "NRA"]);
            // The neighbours, for the context of the bases at the edges.
            assert_eq!(
                (reference.before, reference.after),
                (Some(b'T'), Some(b'N'))
            );

            // Cut short where the sequence begins or ends.
            let (reference, _) = resolver
                .native(&record(1, "2M", "CG", md.map(|_| "2")))
                .unwrap();
            assert_eq!(flanked(&reference)[0], "A");
            let (reference, _) = resolver
                .native(&record(14, "2M", "AC", md.map(|_| "2")))
                .unwrap();
            assert_eq!(flanked(&reference)[2], "");
            assert_eq!(reference.left, b"CGT");

            // A skipped region is part of the span.
            let (reference, _) = resolver
                .native(&record(0, "1M5N1M", "AA", md.map(|_| "1C0")))
                .unwrap();
            assert_eq!(reference.right, b"tNR");
        }
        // An alignment past the end of its sequence keeps its tag's bases and
        // gets what flanks there are; without the tag it is refused.
        let (reference, _) = resolver
            .native(&record(14, "4M", "ACGT", Some("4")))
            .unwrap();
        assert_eq!(flanked(&reference), ["CGT", "ACGT", ""]);
        assert_eq!((reference.before, reference.after), (Some(b'T'), None));
        // One that begins right after the end has the bases before it, one
        // that begins further on has none.
        let (reference, _) = resolver.native(&record(16, "2M", "AC", Some("2"))).unwrap();
        assert_eq!(flanked(&reference), ["TAC", "AC", ""]);
        let (reference, _) = resolver.native(&record(17, "2M", "AC", Some("2"))).unwrap();
        assert_eq!(flanked(&reference), ["", "AC", ""]);
        assert_eq!((reference.before, reference.after), (None, None));
        // A sequence the reference does not have gives no flanks.
        let read = Record {
            reference_id: Some(1),
            ..record(0, "4M", "ACGT", Some("4"))
        };
        let (reference, _) = resolver.native(&read).unwrap();
        assert_eq!(flanked(&reference), ["", "ACGT", ""]);

        // Without flanks asked for, or without a reference, there are none;
        // the neighbours of bases from the reference stay.
        let mut resolver = ReferenceResolver::new(&header, Some(&memory));
        let (reference, _) = resolver.native(&record(4, "4M", "ACGT", None)).unwrap();
        assert_eq!(flanked(&reference), ["", "acgt", ""]);
        assert_eq!(
            (reference.before, reference.after),
            (Some(b'T'), Some(b'N'))
        );
        let (reference, _) = resolver
            .native(&record(4, "4M", "ACGT", Some("4")))
            .unwrap();
        assert_eq!(flanked(&reference), ["", "acgt", ""]);
        assert_eq!(
            (reference.before, reference.after),
            (Some(b'T'), Some(b'N'))
        );
        let mut resolver = ReferenceResolver::new(&header, None).with_flanks(3);
        let (reference, _) = resolver
            .native(&record(4, "4M", "ACGT", Some("4")))
            .unwrap();
        assert_eq!(flanked(&reference), ["", "ACGT", ""]);
        assert_eq!((reference.before, reference.after), (None, None));
    }

    #[test]
    fn input_not_sorted_by_position_is_read_by_region() {
        let header = header();
        let counting = Counting::new(both());
        let mut resolver = ReferenceResolver::new(&header, Some(&counting)).with_flanks(2);
        let mut sorted = ReferenceResolver::new(&header, Some(&counting)).with_flanks(2);
        let reads = [
            record(6, "3M", "ACG", None),
            Record {
                reference_id: Some(1),
                ..record(2, "2M", "TT", Some("2"))
            },
            record(4, "3M", "ACG", None),
            record(5, "3M", "ACG", Some("3")),
            record(0, "2M", "AC", None),
            Record {
                reference_id: Some(1),
                ..record(5, "3M", "TTT", None)
            },
        ];
        for (index, read) in reads.iter().enumerate() {
            let mine = resolver.native(read).map(|(reference, origin)| {
                (
                    flanked(&reference),
                    reference.before,
                    reference.after,
                    origin,
                )
            });
            let theirs = sorted.native(read).map(|(reference, origin)| {
                (
                    flanked(&reference),
                    reference.before,
                    reference.after,
                    origin,
                )
            });
            assert_eq!(mine.unwrap(), theirs.unwrap(), "read {index}");
            // A fresh one for the next read sees it first, so it reads whole
            // sequences.
            sorted = ReferenceResolver::new(&header, Some(&counting)).with_flanks(2);
            assert_eq!(resolver.is_unsorted(), index >= 2, "read {index}");
        }
        // chr1 and chr2 whole by the first resolver, then two regions of chr1
        // and one of chr2 for the last three reads (the fourth lies within the
        // bases read for the third); six whole sequences by the fresh ones.
        assert_eq!(counting.reads(), (2 + 6, 3));
    }

    #[test]
    fn the_bases_of_a_sequence_are_counted_once() {
        assert_eq!(composition(CHR1), [4, 4, 3, 3, 2]);
        assert_eq!(composition(b""), [0; 5]);
        assert_eq!(composition(b"acgtnACGTN-"), [2, 2, 2, 2, 3]);

        let header = header();
        let counting = Counting::new(both());
        let compositions = Compositions::new(2);
        for _ in 0..2 {
            let mut resolver =
                ReferenceResolver::new(&header, Some(&counting)).with_compositions(&compositions);
            for id in [0, 1] {
                resolver.native(&on(id)).unwrap();
            }
        }
        assert_eq!(compositions.get(0), Some([4, 4, 3, 3, 2]));
        assert_eq!(compositions.get(1), Some([0, 0, 0, 8, 0]));
        assert_eq!(compositions.get(2), None);
        // Bases read by region are not counted.
        let compositions = Compositions::new(2);
        let mut resolver =
            ReferenceResolver::new(&header, Some(&counting)).with_compositions(&compositions);
        for id in [1, 0] {
            resolver.native(&on(id)).unwrap();
        }
        assert_eq!(
            (compositions.get(0), compositions.get(1).is_some()),
            (None, true)
        );
    }
}
