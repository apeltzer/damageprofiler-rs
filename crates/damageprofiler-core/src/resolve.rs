//! Finding the reference bases under a record.
//!
//! An [`AlignmentView`](crate::view::AlignmentView) is handed the reference
//! bases under the alignment and does no lookup of its own. This module
//! produces them, from the `MD` tag or from a [`ReferenceProvider`], under one
//! of two sets of rules: those of DamageProfiler 1.1 and those of the native
//! mode.

use std::sync::Arc;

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

/// Produces the [`AlignedReference`] of one record after the other.
///
/// It keeps the reference sequence it used last, so records sorted by position
/// cost one lookup per sequence, and reuses its buffers.
pub struct ReferenceResolver<'a> {
    header: &'a Header,
    provider: Option<&'a dyn ReferenceProvider>,
    contig: Option<(u32, Arc<[u8]>)>,
    bases: Vec<u8>,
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
            bases: Vec::new(),
            md: Vec::new(),
        }
    }

    /// The reference sequence the record is aligned to and its start on it.
    fn placement(&mut self, record: &Record) -> Result<(Arc<[u8]>, u64), ResolveError> {
        let provider = self.provider.expect("only called with a provider");
        let (Some(id), Some(position)) = (record.reference_id, record.position) else {
            return Err(ResolveError::Unplaced);
        };
        if let Some((cached, contig)) = &self.contig
            && *cached == id
        {
            return Ok((Arc::clone(contig), position));
        }
        let info = self
            .header
            .reference(Some(id))
            .ok_or(ResolveError::Unplaced)?;
        // Let go of the previous sequence before the next one is read.
        self.contig = None;
        let contig = provider.sequence(&info.name)?;
        self.contig = Some((id, Arc::clone(&contig)));
        Ok((contig, position))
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
        let (contig, position) = self.placement(record)?;
        htsjdk_md(
            &record.cigar,
            &record.sequence,
            position,
            &contig,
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
    /// * With a usable `MD` tag, the bases come from it. The bases next to the
    ///   alignment are then unknown.
    /// * Otherwise they are cut from the reference as stored, together with the
    ///   base before and the base after the alignment where there is one.
    ///
    /// Which of the two should win when both are available is settled with the
    /// context-aware counting of milestone M4; until then the tag wins, because
    /// it cannot belong to another reference than the one the reads were
    /// aligned to.
    pub fn native(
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
        let (contig, position) = self.placement(record)?;
        let length = contig.len() as u64;
        let end = position + record.reference_span();
        if end > length {
            return Err(ResolveError::PastTheEnd { end, length });
        }
        self.bases.clear();
        let mut at = position as usize;
        for op in &record.cigar {
            let len = op.len as usize;
            if op.kind == CigarKind::Skip {
                at += len;
            } else if op.kind.consumes_reference() {
                self.bases.extend_from_slice(&contig[at..at + len]);
                at += len;
            }
        }
        let reference = AlignedReference {
            bases: &self.bases,
            before: position.checked_sub(1).map(|i| contig[i as usize]),
            after: contig.get(end as usize).copied(),
        };
        Ok((
            reference,
            own.map_or(Origin::Reference, Origin::ReferenceAfterMd),
        ))
    }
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
        }
    }

    fn memory() -> MemoryReference {
        let mut memory = MemoryReference::new();
        memory.insert(b"chr1", CHR1);
        memory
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
    fn a_usable_md_tag_wins_over_the_reference() {
        let header = header();
        let memory = memory();
        let mut resolver = ReferenceResolver::new(&header, Some(&memory));
        // The tag claims a T where chr1 has a G.
        let read = record(0, "4M", "ACGT", Some("2T1"));
        let (reference, _) = resolver.htsjdk(&read).unwrap();
        assert_eq!(reference.bases, b"ACTT");
        let (reference, _) = resolver.native(&read).unwrap();
        assert_eq!(text(&reference), ("ACTT".into(), None, None));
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

    struct Counting(MemoryReference, AtomicUsize);

    impl ReferenceProvider for Counting {
        fn sequence(&self, name: &[u8]) -> Result<Arc<[u8]>, ReferenceError> {
            self.1.fetch_add(1, Ordering::Relaxed);
            self.0.sequence(name)
        }

        fn length(&self, name: &[u8]) -> Option<u64> {
            self.0.length(name)
        }
    }

    #[test]
    fn a_sequence_is_looked_up_once_for_consecutive_reads() {
        let header = header();
        let mut memory = memory();
        memory.insert(b"chr2", b"TTTTTTTT");
        let counting = Counting(memory, AtomicUsize::new(0));
        let mut resolver = ReferenceResolver::new(&header, Some(&counting));
        let on = |id: u32| Record {
            reference_id: Some(id),
            ..record(0, "4M", "ACGT", None)
        };
        for id in [0, 0, 0, 1, 1, 0] {
            resolver.native(&on(id)).unwrap();
            resolver.htsjdk(&on(id)).unwrap();
        }
        assert_eq!(counting.1.load(Ordering::Relaxed), 3);
    }
}
