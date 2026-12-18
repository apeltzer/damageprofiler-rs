//! The position convention of the `profile` command.

use super::{
    AlignedReference, AlignmentView, CLIP, Column, ColumnKind, Context, EventSink, GAP, Shape,
    WalkError,
};
use crate::record::{CigarKind, CigarOp, Record};

/// The native position convention (PLAN.md, OP-08).
///
/// * Positions count from the ends of the sequenced molecule. Soft-clipped and
///   hard-clipped bases belong to the molecule, so they shift the positions of
///   the bases after them.
/// * Soft-clipped bases are reported as [`ColumnKind::SoftClip`] so that a sink
///   can tell them apart; they are not aligned to anything and are not meant to
///   enter base composition or mismatch counts.
/// * Deleted reference bases are reported. A deletion lies between two read
///   bases; its distance from an end is the number of molecule bases between
///   that end and the deletion. So `pos5` equals that of the base after it and
///   `pos3` that of the base before it, and `pos5 + pos3` is the molecule length.
/// * Skipped regions (`N`) are not reported.
/// * Bases are folded to uppercase. A reverse-strand read is reverse-complemented
///   together with its reference, IUPAC codes included.
/// * CpG context is given for every reference C and G, from the neighbouring
///   reference base. It is [`Context::Unknown`] at the edge of the alignment
///   unless the [`AlignedReference`] carries the flanking base, next to a
///   skipped region, and next to anything that is not `A`, `C`, `G` or `T`.
/// * `length` is the length of the molecule, clipped bases included.
///   `edit_distance` is mismatches plus inserted plus deleted bases, as the SAM
///   specification defines `NM`: only two equal bases out of `A`, `C`, `G`, `T`
///   are a match. Clipped bases do not count.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct NativeView;

/// Complement of an uppercase base or IUPAC code; anything else is left alone.
#[inline]
const fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' | b'U' => b'A',
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        other => other,
    }
}

#[inline]
const fn is_acgt(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T')
}

/// Context of reference base `base` given its neighbours on the forward strand.
#[inline]
fn context(base: u8, previous: Option<u8>, next: Option<u8>) -> Context {
    let (neighbour, partner) = match base {
        b'C' => (next, b'G'),
        b'G' => (previous, b'C'),
        _ => return Context::None,
    };
    match neighbour {
        Some(n) if n == partner => Context::CpG,
        Some(n) if is_acgt(n) => Context::NonCpG,
        _ => Context::Unknown,
    }
}

/// The reference base that follows index `end - 1` on the reference, looking
/// through the operations that come next.
fn base_after(rest: &[CigarOp], reference: &AlignedReference<'_>, end: usize) -> Option<u8> {
    for op in rest.iter().filter(|op| op.len > 0) {
        match op.kind {
            CigarKind::Skip => return None,
            kind if kind.consumes_reference() => {
                return Some(reference.bases[end].to_ascii_uppercase());
            }
            _ => {}
        }
    }
    reference.after.map(|b| b.to_ascii_uppercase())
}

impl AlignmentView for NativeView {
    fn walk<S: EventSink>(
        &self,
        record: &Record,
        reference: &AlignedReference<'_>,
        sink: &mut S,
    ) -> Result<(), WalkError> {
        let shape = Shape::check(record, reference)?;
        let molecule =
            (shape.read_bases() + shape.hard_clipped_left + shape.hard_clipped_right) as u32;
        let reverse = record.flags.is_reverse();
        let strand = record.strand();
        let orient = |base: u8| if reverse { complement(base) } else { base };
        // `before` is the number of molecule bases left of a position, in stored orientation.
        let base_positions = |before: u32| {
            let (near, far) = (before, molecule - 1 - before);
            if reverse { (far, near) } else { (near, far) }
        };

        let mut before = shape.hard_clipped_left as u32;
        let (mut read_index, mut reference_index) = (0usize, 0usize);
        let mut previous = reference.before.map(|b| b.to_ascii_uppercase());
        let mut mismatches = 0u32;

        for (i, op) in record.cigar.iter().enumerate() {
            match op.kind {
                CigarKind::Match
                | CigarKind::SequenceMatch
                | CigarKind::SequenceMismatch
                | CigarKind::Deletion => {
                    let end = reference_index + op.len as usize;
                    let after_op = base_after(&record.cigar[i + 1..], reference, end);
                    for j in reference_index..end {
                        let reference_base = reference.bases[j].to_ascii_uppercase();
                        let next = if j + 1 < end {
                            Some(reference.bases[j + 1].to_ascii_uppercase())
                        } else {
                            after_op
                        };
                        let context = context(reference_base, previous, next);
                        previous = Some(reference_base);
                        if op.kind == CigarKind::Deletion {
                            let (pos5, pos3) = if reverse {
                                (molecule - before, before)
                            } else {
                                (before, molecule - before)
                            };
                            sink.column(&Column {
                                strand,
                                kind: ColumnKind::Deletion,
                                pos5,
                                pos3,
                                reference: orient(reference_base),
                                read: GAP,
                                quality: None,
                                context,
                            });
                        } else {
                            let read = record.sequence[read_index].to_ascii_uppercase();
                            mismatches += u32::from(!(is_acgt(read) && read == reference_base));
                            let (pos5, pos3) = base_positions(before);
                            sink.column(&Column {
                                strand,
                                kind: ColumnKind::Aligned,
                                pos5,
                                pos3,
                                reference: orient(reference_base),
                                read: orient(read),
                                quality: record.qualities.get(read_index).copied(),
                                context,
                            });
                            read_index += 1;
                            before += 1;
                        }
                    }
                    reference_index = end;
                }
                CigarKind::Insertion | CigarKind::SoftClip => {
                    let (kind, facing) = if op.kind == CigarKind::Insertion {
                        (ColumnKind::Insertion, GAP)
                    } else {
                        (ColumnKind::SoftClip, CLIP)
                    };
                    for _ in 0..op.len {
                        let (pos5, pos3) = base_positions(before);
                        sink.column(&Column {
                            strand,
                            kind,
                            pos5,
                            pos3,
                            reference: facing,
                            read: orient(record.sequence[read_index].to_ascii_uppercase()),
                            quality: record.qualities.get(read_index).copied(),
                            context: Context::None,
                        });
                        read_index += 1;
                        before += 1;
                    }
                }
                CigarKind::Skip => previous = None,
                CigarKind::HardClip | CigarKind::Pad => {}
            }
        }

        let edit_distance = mismatches + shape.inserted as u32 + shape.deleted as u32;
        sink.read(&shape.summary(record.strand(), molecule, edit_distance));
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::view::testing::{Collect, from_five_prime, record, walk};

    fn contexts(sink: &Collect) -> Vec<Context> {
        let mut columns = sink.columns.clone();
        columns.sort_by_key(|c| c.pos5);
        columns.iter().map(|c| c.context).collect()
    }

    #[test]
    fn clipped_bases_shift_positions() {
        let sink = walk(&NativeView, &record("3H2S3M1S", "TTACGA", false), "ACG");
        assert_eq!(
            from_five_prime(&sink),
            ["3:0>T", "4:0>T", "5:A>A", "6:C>C", "7:G>G", "8:0>A"]
        );
        let kinds: Vec<_> = sink.columns.iter().map(|c| c.kind).collect();
        assert_eq!(kinds[0], ColumnKind::SoftClip);
        assert_eq!(kinds[2], ColumnKind::Aligned);
        let summary = sink.reads[0];
        assert_eq!((summary.length, summary.edit_distance), (9, 0));
        assert_eq!((summary.soft_clipped, summary.hard_clipped), (3, 3));
    }

    #[test]
    fn reverse_read_counts_from_the_end_of_the_stored_sequence() {
        // Trailing hard clip is at the 5' end of a reverse-strand molecule.
        let sink = walk(&NativeView, &record("3M2H", "ACG", true), "ATG");
        assert_eq!(from_five_prime(&sink), ["2:C>C", "3:A>G", "4:T>T"]);
        assert!(sink.columns.iter().all(|c| c.pos5 + c.pos3 == 4));
    }

    #[test]
    fn deletion_sits_between_its_neighbours() {
        // Molecule of 4 bases, 2 bases deleted after the second.
        let forward = walk(&NativeView, &record("2M2D2M", "ACAC", false), "ACGTAC");
        let deleted: Vec<_> = forward
            .columns
            .iter()
            .filter(|c| c.kind == ColumnKind::Deletion)
            .map(|c| (c.pos5, c.pos3, c.reference, c.read))
            .collect();
        assert_eq!(deleted, [(2, 2, b'G', GAP), (2, 2, b'T', GAP)]);
        assert_eq!(forward.reads[0].edit_distance, 2);

        // One base deleted after the first stored base of a reverse read: three
        // molecule bases lie between the 5' end and the deletion, one after it.
        let reverse = walk(&NativeView, &record("1M1D3M", "ACAC", true), "AGCAC");
        let deleted: Vec<_> = reverse
            .columns
            .iter()
            .filter(|c| c.kind == ColumnKind::Deletion)
            .map(|c| (c.pos5, c.pos3, c.reference))
            .collect();
        assert_eq!(deleted, [(3, 1, b'C')]);
    }

    #[test]
    fn insertion_faces_a_gap() {
        let sink = walk(&NativeView, &record("2M1I2M", "ACTGT", false), "ACGT");
        assert_eq!(
            from_five_prime(&sink),
            ["0:A>A", "1:C>C", "2:->T", "3:G>G", "4:T>T"]
        );
        assert_eq!(sink.reads[0].edit_distance, 1);
    }

    #[test]
    fn bases_are_folded_and_iupac_codes_complemented() {
        let sink = walk(&NativeView, &record("3M", "arN", true), "AYn");
        assert_eq!(from_five_prime(&sink), ["0:N>N", "1:R>Y", "2:T>T"]);
        // Only equal A, C, G, T count as a match.
        assert_eq!(sink.reads[0].edit_distance, 2);
    }

    #[test]
    fn cpg_context_inside_an_alignment() {
        // Reference A C G C A G: C1 and G2 form a CpG, C3 is followed by A, G5 is preceded by A.
        let sink = walk(&NativeView, &record("6M", "ACGCAG", false), "ACGCAG");
        assert_eq!(
            contexts(&sink),
            [
                Context::None,
                Context::CpG,
                Context::CpG,
                Context::NonCpG,
                Context::None,
                Context::NonCpG
            ]
        );
    }

    #[test]
    fn cpg_context_is_unknown_at_the_edges_without_flanks() {
        let r = record("2M", "GC", false);
        let plain = walk(&NativeView, &r, "GC");
        assert_eq!(contexts(&plain), [Context::Unknown, Context::Unknown]);

        let mut sink = Collect::default();
        let flanked = AlignedReference {
            bases: b"GC",
            before: Some(b'c'),
            after: Some(b'T'),
        };
        NativeView.walk(&r, &flanked, &mut sink).unwrap();
        assert_eq!(contexts(&sink), [Context::CpG, Context::NonCpG]);
    }

    #[test]
    fn cpg_context_survives_orientation_and_looks_through_indels() {
        // Reverse strand: the classes are those of the forward reference.
        let sink = walk(&NativeView, &record("3M", "ACG", true), "ACG");
        assert_eq!(from_five_prime(&sink), ["0:C>C", "1:G>G", "2:T>T"]);
        assert_eq!(contexts(&sink), [Context::CpG, Context::CpG, Context::None]);

        // An insertion between C and G does not change the reference: still a CpG.
        let sink = walk(&NativeView, &record("1M1I1M", "CTG", false), "CG");
        assert_eq!(contexts(&sink), [Context::CpG, Context::None, Context::CpG]);

        // A deleted G still makes the C before it a CpG, and is one itself.
        let sink = walk(&NativeView, &record("1M1D1M", "CA", false), "CGA");
        let c: Vec<_> = sink.columns.iter().map(|c| (c.kind, c.context)).collect();
        assert_eq!(
            c,
            [
                (ColumnKind::Aligned, Context::CpG),
                (ColumnKind::Deletion, Context::CpG),
                (ColumnKind::Aligned, Context::None)
            ]
        );
    }

    #[test]
    fn cpg_context_is_unknown_across_a_skip_and_next_to_n() {
        let sink = walk(&NativeView, &record("1M5N1M", "CG", false), "CG");
        assert_eq!(contexts(&sink), [Context::Unknown, Context::Unknown]);
        let sink = walk(&NativeView, &record("3M", "CNG", false), "CNG");
        assert_eq!(
            contexts(&sink),
            [Context::Unknown, Context::None, Context::Unknown]
        );
    }

    #[test]
    fn a_rejected_record_leaves_the_sink_untouched() {
        let mut sink = Collect::default();
        let result = NativeView.walk(
            &record("2M1D2M", "ACGT", false),
            &AlignedReference::new(b"ACGT"),
            &mut sink,
        );
        assert_eq!(
            result,
            Err(WalkError::ReferenceLength {
                cigar: 5,
                reference: 4
            })
        );
        assert!(sink.columns.is_empty() && sink.reads.is_empty());
    }
}
