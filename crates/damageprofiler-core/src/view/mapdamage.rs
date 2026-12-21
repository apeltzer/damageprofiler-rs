//! The position convention of mapDamage 2.2.3.

use super::native::REPORTED;
use super::{
    AlignedReference, AlignmentView, CLIP, Column, ColumnKind, Context, EventSink, GAP, Shape,
    WalkError,
};
use crate::record::{CigarKind, Record};

/// How mapDamage 2.2.3 sees an alignment.
///
/// mapDamage lines the aligned part of a read up with the reference under it,
/// with a gap in the reference for every inserted base and one in the read
/// for every deleted base, and counts the columns of that alignment from each
/// end. So:
///
/// * Positions are those of the gapped alignment: an inserted and a deleted
///   base each take a position of their own, and `pos5 + pos3 + 1` is the
///   number of columns.
/// * Clipped bases are not part of it and shift no position. A soft-clipped
///   base is reported as [`ColumnKind::SoftClip`] for the end that its clip
///   is at: its distance from that end, counted from the alignment outwards,
///   and `u32::MAX` for the other end. mapDamage counts a clip of `n` bases
///   once at each of the positions 1 to `n` of its end, the same counts in
///   either order. It does not look at the quality of a clipped base, so the
///   column has none. Hard clips are not reported.
/// * Skipped regions (`N`) are left out, and the columns after them keep
///   their places. mapDamage 2.2.3 does not handle them: it lines the read up
///   with the reference as if the skipped bases were aligned.
/// * Bases are folded to uppercase. A reverse-strand read is reverse-complemented
///   together with its reference, IUPAC codes included. Which columns count is
///   the sink's business: mapDamage counts those whose two bytes are among
///   `A`, `C`, `G`, `T` and the gap.
/// * No context: mapDamage does not tell CpG apart.
/// * `length` is the span of the alignment on the reference, deletions and
///   skipped regions included, which is what mapDamage counts in
///   `lgdistribution.txt`. `edit_distance` is mismatches plus inserted plus
///   deleted bases, as in [`super::NativeView`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct MapDamageView;

impl AlignmentView for MapDamageView {
    fn walk<S: EventSink>(
        &self,
        record: &Record,
        reference: &AlignedReference<'_>,
        sink: &mut S,
    ) -> Result<(), WalkError> {
        let shape = Shape::check(record, reference)?;
        let columns = (shape.aligned + shape.inserted + shape.deleted) as u32;
        let reverse = record.flags.is_reverse();
        let strand = record.strand();
        let reported = &REPORTED[usize::from(reverse)];
        let window = sink.window().unwrap_or(u32::MAX);
        // `before` is the number of columns of the alignment left of one, in
        // stored orientation.
        let positions = |before: u32| {
            let (near, far) = (before, columns - 1 - before);
            if reverse { (far, near) } else { (near, far) }
        };
        let quality = |index: usize| record.qualities.get(index).copied();

        let mut before = 0u32;
        let (mut read_index, mut reference_index) = (0usize, 0usize);
        let mut seen_column = false;
        let mut mismatches = 0u32;
        for op in &record.cigar {
            let len = op.len as usize;
            match op.kind {
                CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                    for j in 0..len {
                        let base = reference.bases[reference_index + j];
                        let read = record.sequence[read_index + j];
                        let (base, read) = (reported[base as usize], reported[read as usize]);
                        mismatches +=
                            u32::from(!matches!(read, b'A' | b'C' | b'G' | b'T') || read != base);
                        let (pos5, pos3) = positions(before + j as u32);
                        if pos5 < window || pos3 < window {
                            sink.column(&Column {
                                strand,
                                kind: ColumnKind::Aligned,
                                pos5,
                                pos3,
                                reference: base,
                                read,
                                quality: quality(read_index + j),
                                context: Context::None,
                            });
                        }
                    }
                    read_index += len;
                    reference_index += len;
                    before += op.len;
                    seen_column = true;
                }
                CigarKind::Insertion => {
                    for j in 0..len {
                        let (pos5, pos3) = positions(before + j as u32);
                        if pos5 < window || pos3 < window {
                            sink.column(&Column {
                                strand,
                                kind: ColumnKind::Insertion,
                                pos5,
                                pos3,
                                reference: GAP,
                                read: reported[record.sequence[read_index + j] as usize],
                                quality: quality(read_index + j),
                                context: Context::None,
                            });
                        }
                    }
                    read_index += len;
                    before += op.len;
                    seen_column = true;
                }
                CigarKind::Deletion => {
                    for j in 0..len {
                        let (pos5, pos3) = positions(before + j as u32);
                        if pos5 < window || pos3 < window {
                            sink.column(&Column {
                                strand,
                                kind: ColumnKind::Deletion,
                                pos5,
                                pos3,
                                reference: reported[reference.bases[reference_index + j] as usize],
                                read: GAP,
                                quality: None,
                                context: Context::None,
                            });
                        }
                    }
                    reference_index += len;
                    before += op.len;
                    seen_column = true;
                }
                CigarKind::SoftClip => {
                    // A clip before the first column is at the left end of
                    // the alignment, any other at the right end.
                    let at_five_prime = seen_column == reverse;
                    for j in 0..len {
                        // Counted from the alignment outwards.
                        let outwards = if seen_column { j } else { len - 1 - j } as u32;
                        let (pos5, pos3) = if at_five_prime {
                            (outwards, u32::MAX)
                        } else {
                            (u32::MAX, outwards)
                        };
                        if pos5 < window || pos3 < window {
                            sink.column(&Column {
                                strand,
                                kind: ColumnKind::SoftClip,
                                pos5,
                                pos3,
                                reference: CLIP,
                                read: reported[record.sequence[read_index + j] as usize],
                                quality: None,
                                context: Context::None,
                            });
                        }
                    }
                    read_index += len;
                }
                CigarKind::Skip | CigarKind::HardClip | CigarKind::Pad => {}
            }
        }

        let edit_distance = mismatches + shape.inserted as u32 + shape.deleted as u32;
        let span = u32::try_from(shape.reference_span).unwrap_or(u32::MAX);
        sink.read(&shape.summary(strand, span, edit_distance));
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::view::testing::{Collect, record, walk};

    /// The columns that are not clipped as `pos:reference>read`, ordered by
    /// their distance from the 5' end, or from the 3' end.
    fn from_end(sink: &Collect, five_prime: bool) -> Vec<String> {
        let mut columns: Vec<_> = sink
            .columns
            .iter()
            .filter(|c| c.kind != ColumnKind::SoftClip)
            .map(|c| {
                (
                    if five_prime { c.pos5 } else { c.pos3 },
                    c.reference,
                    c.read,
                )
            })
            .collect();
        columns.sort_unstable();
        columns
            .iter()
            .map(|(pos, reference, read)| format!("{pos}:{}>{}", *reference as char, *read as char))
            .collect()
    }

    #[test]
    fn insertions_and_deletions_take_positions_of_their_own() {
        // Read ACGTA with an inserted G after AC and two deleted reference
        // bases after the next T: AC G T -- A.
        let sink = walk(
            &MapDamageView,
            &record("2M1I1M2D1M", "ACGTA", false),
            "ACTCCA",
        );
        assert_eq!(
            from_end(&sink, true),
            [
                "0:A>A", "1:C>C", "2:->G", "3:T>T", "4:C>-", "5:C>-", "6:A>A"
            ]
        );
        assert_eq!(
            from_end(&sink, false),
            [
                "0:A>A", "1:C>-", "2:C>-", "3:T>T", "4:->G", "5:C>C", "6:A>A"
            ]
        );
        let summary = sink.reads[0];
        assert_eq!(summary.length, Some(6), "the span on the reference");
        assert_eq!(summary.edit_distance, 3);
    }

    #[test]
    fn a_reverse_read_is_counted_from_its_last_base() {
        // Stored ACGG against ACGT: the molecule is CCGT against ACGT turned
        // around, so its 5' end is the complement of the last base.
        let sink = walk(&MapDamageView, &record("4M", "ACGG", true), "ACGT");
        assert_eq!(from_end(&sink, true), ["0:A>C", "1:C>C", "2:G>G", "3:T>T"]);
        assert_eq!(from_end(&sink, false), ["0:T>T", "1:G>G", "2:C>C", "3:A>C"]);
        assert!(
            sink.columns
                .iter()
                .all(|c| c.strand == crate::record::Strand::Reverse)
        );
        assert_eq!(sink.reads[0].edit_distance, 1);

        // An inserted base is complemented too: a stored G is a C.
        let sink = walk(&MapDamageView, &record("2M1I1M", "ACGT", true), "ACT");
        assert_eq!(from_end(&sink, true), ["0:A>A", "1:->C", "2:G>G", "3:T>T"]);
    }

    #[test]
    fn clipped_bases_shift_nothing_and_count_at_their_end() {
        // Two bases clipped on the left after a hard clip, one on the right.
        let sink = walk(&MapDamageView, &record("3H2S3M1S", "TTACGA", false), "ACG");
        assert_eq!(from_end(&sink, true), ["0:A>A", "1:C>C", "2:G>G"]);
        let clips: Vec<(u32, u32, u8)> = sink
            .columns
            .iter()
            .filter(|c| c.kind == ColumnKind::SoftClip)
            .map(|c| (c.pos5, c.pos3, c.read))
            .collect();
        assert_eq!(
            clips,
            [
                (1, u32::MAX, b'T'),
                (0, u32::MAX, b'T'),
                (u32::MAX, 0, b'A')
            ]
        );
        assert!(
            sink.columns
                .iter()
                .filter(|c| c.kind == ColumnKind::SoftClip)
                .all(|c| c.quality.is_none() && c.reference == CLIP)
        );
        // On the reverse strand the left clip is at the 3' end.
        let sink = walk(&MapDamageView, &record("2S3M1S", "TTACGA", true), "ACG");
        let ends: Vec<(u32, u32)> = sink
            .columns
            .iter()
            .filter(|c| c.kind == ColumnKind::SoftClip)
            .map(|c| (c.pos5, c.pos3))
            .collect();
        assert_eq!(ends, [(u32::MAX, 1), (u32::MAX, 0), (0, u32::MAX)]);
    }

    #[test]
    fn a_skipped_region_is_left_out() {
        let sink = walk(&MapDamageView, &record("2M5N2M", "ACGT", false), "ACGT");
        assert_eq!(from_end(&sink, true), ["0:A>A", "1:C>C", "2:G>G", "3:T>T"]);
        assert_eq!(sink.reads[0].length, Some(9));
    }

    #[test]
    fn qualities_go_with_their_bases() {
        let mut record = record("1M1I1M1D", "ACG", true);
        record.qualities = vec![10, 20, 30];
        let sink = walk(&MapDamageView, &record, "AGT");
        let mut qualities: Vec<(u32, Option<u8>)> =
            sink.columns.iter().map(|c| (c.pos5, c.quality)).collect();
        qualities.sort_unstable();
        assert_eq!(
            qualities,
            [(0, None), (1, Some(30)), (2, Some(20)), (3, Some(10))]
        );
    }

    #[test]
    fn columns_beyond_the_window_are_not_reported() {
        let record = record("10M", "ACGTACGTAC", false);
        let mut sink = Collect {
            window: Some(2),
            ..Collect::default()
        };
        MapDamageView
            .walk(&record, &AlignedReference::new(b"ACGTACGTAC"), &mut sink)
            .unwrap();
        let mut positions: Vec<u32> = sink.columns.iter().map(|c| c.pos5).collect();
        positions.sort_unstable();
        assert_eq!(positions, [0, 1, 8, 9]);
        assert_eq!(sink.reads.len(), 1);
    }
}
