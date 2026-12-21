//! The alignment as DamageProfiler 1.1 sees it.

use super::{
    AlignedReference, AlignmentView, CLIP, Column, ColumnKind, Context, EventSink, GAP, Reach,
    Shape, WalkError,
};
use crate::record::{CigarKind, Record};

/// The position convention of DamageProfiler 1.1 (`dp-1.1`).
///
/// The Java tool never looks at the CIGAR itself. It asks htsjdk for a
/// pseudo-reference as long as the read (`SequenceUtil.makeReferenceFromAlignment`)
/// and compares the two strings character by character. This view reports
/// exactly those character pairs:
///
/// * Positions are indices into the stored read, soft clips included. A
///   `5S45M` read has its first aligned base at position 5.
/// * A soft-clipped base faces the character `0`, an inserted base faces `-`.
/// * Deleted and skipped reference bases do not appear at all, so the tool
///   cannot see a deletion.
/// * Hard clips do not shift positions.
/// * A reverse-strand read is reverse-complemented together with its
///   pseudo-reference. Complementing follows htsjdk: only `A`, `C`, `G`, `T`
///   and their lowercase forms change.
/// * Bytes are passed on as they are. The Java code only recognises uppercase
///   `A`, `C`, `G`, `T`, and a sink that reproduces it has to do the same.
/// * `length` is the length of the stored read. `edit_distance` is the Hamming
///   distance of the two strings: mismatches, inserted bases and soft-clipped
///   bases.
/// * CpG context is not reported.
///
/// The reference handed to `walk` has to hold what htsjdk would put at aligned
/// positions: the read base where the `MD` tag says match, the `MD` base
/// elsewhere.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Dp11View;

/// htsjdk's `SequenceUtil.complement`: everything but the four bases is left alone.
#[inline]
const fn complement(base: u8) -> u8 {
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

/// What a byte of a forward-strand and of a reverse-strand read is reported
/// as. A table and not a branch, because which base comes next cannot be
/// foreseen.
const REPORTED: [[u8; 256]; 2] = {
    let mut reported = [[0; 256]; 2];
    let mut byte = 0;
    while byte < 256 {
        reported[0][byte] = byte as u8;
        reported[1][byte] = complement(byte as u8);
        byte += 1;
    }
    reported
};

impl AlignmentView for Dp11View {
    fn walk<S: EventSink>(
        &self,
        record: &Record,
        reference: &AlignedReference<'_>,
        sink: &mut S,
    ) -> Result<(), WalkError> {
        let shape = Shape::check(record, reference)?;
        let length = record.sequence.len() as u32;
        let last = length.saturating_sub(1);
        let reverse = record.flags.is_reverse();
        let strand = record.strand();
        let reported = &REPORTED[usize::from(reverse)];
        let reach = Reach::new(sink.window(), length);
        let (mut read_index, mut reference_index) = (0usize, 0usize);
        let mut differing = 0u32;

        for op in &record.cigar {
            let len = op.len as usize;
            let (kind, facing) = match op.kind {
                CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                    (ColumnKind::Aligned, None)
                }
                CigarKind::Insertion => (ColumnKind::Insertion, Some(GAP)),
                CigarKind::SoftClip => (ColumnKind::SoftClip, Some(CLIP)),
                CigarKind::Deletion => {
                    reference_index += len;
                    continue;
                }
                CigarKind::Skip | CigarKind::HardClip | CigarKind::Pad => continue,
            };
            let read = &record.sequence[read_index..read_index + len];
            let bases = match facing {
                None => &reference.bases[reference_index..reference_index + len],
                Some(_) => &[][..],
            };
            let under = |j: usize| facing.unwrap_or_else(|| bases[j]);
            let (head, tail) = reach.of(read_index as u32, op.len);
            // Out of reach of both ends, a column is only compared.
            differing += match facing {
                None => read[head..tail]
                    .iter()
                    .zip(&bases[head..tail])
                    .map(|(read, base)| u32::from(read != base))
                    .sum::<u32>(),
                Some(facing) => read[head..tail]
                    .iter()
                    .map(|&read| u32::from(read != facing))
                    .sum::<u32>(),
            };
            for j in (0..head).chain(tail..len) {
                let (read_base, reference_base) = (read[j], under(j));
                differing += u32::from(read_base != reference_base);
                let index = (read_index + j) as u32;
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
                    reference: reported[reference_base as usize],
                    read: reported[read_base as usize],
                    quality: record.qualities.get(read_index + j).copied(),
                    context: Context::None,
                });
            }
            read_index += len;
            if facing.is_none() {
                reference_index += len;
            }
        }

        sink.read(&shape.summary(record.strand(), length, differing));
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::view::testing::{from_five_prime, record, walk};

    #[test]
    fn forward_read_counts_from_its_first_base() {
        let sink = walk(&Dp11View, &record("4M", "ACGT", false), "ACTT");
        assert_eq!(from_five_prime(&sink), ["0:A>A", "1:C>C", "2:T>G", "3:T>T"]);
        assert!(sink.columns.iter().all(|c| c.pos5 + c.pos3 == 3));
        assert_eq!(
            (sink.reads[0].length, sink.reads[0].edit_distance),
            (Some(4), 1)
        );
    }

    #[test]
    fn reverse_read_is_reverse_complemented_with_its_reference() {
        // Stored read ACGT against reference ACTT; the molecule reads ACGT reversed and complemented.
        let sink = walk(&Dp11View, &record("4M", "ACGT", true), "ACTT");
        assert_eq!(from_five_prime(&sink), ["0:A>A", "1:A>C", "2:G>G", "3:T>T"]);
        assert_eq!(sink.reads[0].edit_distance, 1);
    }

    #[test]
    fn soft_clips_take_positions_and_count_as_differences() {
        let sink = walk(&Dp11View, &record("2S3M1S", "TTACGA", false), "ACG");
        assert_eq!(
            from_five_prime(&sink),
            ["0:0>T", "1:0>T", "2:A>A", "3:C>C", "4:G>G", "5:0>A"]
        );
        assert_eq!(
            (sink.reads[0].length, sink.reads[0].edit_distance),
            (Some(6), 3)
        );
    }

    #[test]
    fn insertion_faces_a_gap_and_deletion_is_invisible() {
        let sink = walk(&Dp11View, &record("2M1I1M2D2M", "ACTGAC", false), "ACGTTAC");
        assert_eq!(
            from_five_prime(&sink),
            ["0:A>A", "1:C>C", "2:->T", "3:G>G", "4:A>A", "5:C>C"]
        );
        let summary = sink.reads[0];
        assert_eq!((summary.length, summary.edit_distance), (Some(6), 1));
        assert_eq!(
            (summary.inserted, summary.deleted, summary.reference_span),
            (1, 2, 7)
        );
    }

    #[test]
    fn hard_clips_skips_and_padding_do_not_shift_positions() {
        let sink = walk(&Dp11View, &record("5H2M1P10N2M3H", "ACGT", false), "ACGT");
        assert_eq!(from_five_prime(&sink), ["0:A>A", "1:C>C", "2:G>G", "3:T>T"]);
        assert_eq!(sink.reads[0].length, Some(4));
        assert_eq!(sink.reads[0].hard_clipped, 8);
    }

    #[test]
    fn only_the_four_bases_are_complemented() {
        // N, IUPAC codes, the gap and the clip character stay as they are, as in htsjdk.
        let sink = walk(&Dp11View, &record("1S1I3M", "ANRgc", true), "NYa");
        assert_eq!(
            from_five_prime(&sink),
            ["0:t>g", "1:Y>c", "2:N>R", "3:->N", "4:0>T"]
        );
    }

    #[test]
    fn bytes_are_compared_as_they_are() {
        // A lowercase base differs from its uppercase form, as in the Java string comparison.
        let sink = walk(&Dp11View, &record("2M", "AC", false), "aC");
        assert_eq!(sink.reads[0].edit_distance, 1);
    }

    #[test]
    fn qualities_follow_their_bases() {
        let mut r = record("1S2M", "ACG", true);
        r.qualities = vec![10, 20, 30];
        let sink = walk(&Dp11View, &r, "CG");
        let mut by_pos5: Vec<_> = sink.columns.iter().map(|c| (c.pos5, c.quality)).collect();
        by_pos5.sort();
        assert_eq!(by_pos5, [(0, Some(30)), (1, Some(20)), (2, Some(10))]);
    }

    #[test]
    fn a_rejected_record_leaves_the_sink_untouched() {
        let mut sink = crate::view::testing::Collect::default();
        let result = Dp11View.walk(
            &record("4M", "ACG", false),
            &AlignedReference::new(b"ACGT"),
            &mut sink,
        );
        assert_eq!(
            result,
            Err(WalkError::SequenceLength {
                cigar: 4,
                sequence: 3
            })
        );
        assert!(sink.columns.is_empty() && sink.reads.is_empty());
    }
}
