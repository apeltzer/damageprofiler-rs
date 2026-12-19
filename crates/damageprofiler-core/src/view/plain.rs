//! The two views as they were first written: one column after the other,
//! every column reported, nothing looked up in a table.
//!
//! The views in use were rewritten for speed (`docs/decisions/0007-speed.md`).
//! These are kept for the tests, which hold the fast ones against them on
//! made-up alignments.

use super::{
    AlignedReference, CLIP, Column, ColumnKind, Context, EventSink, GAP, Shape, WalkError,
};
use crate::record::{CigarKind, CigarOp, Record};

/// [`NativeView`](super::NativeView), plainly.
pub fn native<S: EventSink>(
    record: &Record,
    reference: &AlignedReference<'_>,
    sink: &mut S,
) -> Result<(), WalkError> {
    use native_parts::{base_after, complement, context, is_acgt};
    let shape = Shape::check(record, reference)?;
    let molecule = (shape.read_bases() + shape.hard_clipped_left + shape.hard_clipped_right) as u32;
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

/// [`Dp11View`](super::Dp11View), plainly.
pub fn dp11<S: EventSink>(
    record: &Record,
    reference: &AlignedReference<'_>,
    sink: &mut S,
) -> Result<(), WalkError> {
    use dp11_parts::complement;
    let shape = Shape::check(record, reference)?;
    let last = record.sequence.len().saturating_sub(1) as u32;
    let reverse = record.flags.is_reverse();
    let strand = record.strand();
    let (mut read_index, mut reference_index) = (0usize, 0usize);
    let mut differing = 0u32;

    for op in &record.cigar {
        let (kind, facing) = match op.kind {
            CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                (ColumnKind::Aligned, None)
            }
            CigarKind::Insertion => (ColumnKind::Insertion, Some(GAP)),
            CigarKind::SoftClip => (ColumnKind::SoftClip, Some(CLIP)),
            CigarKind::Deletion => {
                reference_index += op.len as usize;
                continue;
            }
            CigarKind::Skip | CigarKind::HardClip | CigarKind::Pad => continue,
        };
        for _ in 0..op.len {
            let read = record.sequence[read_index];
            let reference_base = facing.unwrap_or_else(|| {
                let base = reference.bases[reference_index];
                reference_index += 1;
                base
            });
            differing += u32::from(read != reference_base);
            let index = read_index as u32;
            let (pos5, pos3) = if reverse {
                (last - index, index)
            } else {
                (index, last - index)
            };
            sink.column(&Column {
                strand,
                kind,
                pos5,
                pos3,
                reference: if reverse {
                    complement(reference_base)
                } else {
                    reference_base
                },
                read: if reverse { complement(read) } else { read },
                quality: record.qualities.get(read_index).copied(),
                context: Context::None,
            });
            read_index += 1;
        }
    }

    sink.read(&shape.summary(record.strand(), record.sequence.len() as u32, differing));
    Ok(())
}

mod native_parts {
    use super::{AlignedReference, CigarKind, CigarOp, Context};

    /// Complement of an uppercase base or IUPAC code; anything else is left alone.
    #[inline]
    pub const fn complement(base: u8) -> u8 {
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
    pub const fn is_acgt(base: u8) -> bool {
        matches!(base, b'A' | b'C' | b'G' | b'T')
    }

    /// Context of reference base `base` given its neighbours on the forward strand.
    #[inline]
    pub fn context(base: u8, previous: Option<u8>, next: Option<u8>) -> Context {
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
    pub fn base_after(
        rest: &[CigarOp],
        reference: &AlignedReference<'_>,
        end: usize,
    ) -> Option<u8> {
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
}

mod dp11_parts {
    /// htsjdk's `SequenceUtil.complement`: everything but the four bases is left alone.
    #[inline]
    pub const fn complement(base: u8) -> u8 {
        match base {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            b'a' => b't',
            b'c' => b'g',
            b'g' => b'c',
            b't' => b'a',
            other => other,
        }
    }
}
