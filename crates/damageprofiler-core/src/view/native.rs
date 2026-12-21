//! The position convention of the `profile` command.

use super::{
    AlignedReference, AlignmentView, CLIP, Column, ColumnKind, Context, EventSink, GAP, Reach,
    Shape, WalkError,
};
use crate::counts::Symbol;
use crate::record::{CigarKind, CigarOp, Record, Strand};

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
pub(crate) const fn complement(base: u8) -> u8 {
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

/// The reference bases next to the two ends of the molecule of `record`, by
/// the native rules: in `five` those before its 5' end and in `three` those
/// after its 3' end, each the one next to the end first, folded to uppercase
/// and complemented for a reverse-strand read. An end that is clipped, soft
/// or hard, gets none, because where the molecule ends on the reference is
/// not known there.
pub fn flanks(
    record: &Record,
    reference: &AlignedReference<'_>,
    five: &mut Vec<Symbol>,
    three: &mut Vec<Symbol>,
) {
    five.clear();
    three.clear();
    let clipped = |op: Option<&CigarOp>| {
        op.is_some_and(|op| matches!(op.kind, CigarKind::SoftClip | CigarKind::HardClip))
    };
    let left = if clipped(record.cigar.first()) {
        &[][..]
    } else {
        reference.left
    };
    let right = if clipped(record.cigar.last()) {
        &[][..]
    } else {
        reference.right
    };
    let reverse = record.strand() == Strand::Reverse;
    let reported = &REPORTED[usize::from(reverse)];
    let symbol = |&base: &u8| match Symbol::of(reported[usize::from(base)]) {
        Symbol::Gap => Symbol::Other,
        symbol => symbol,
    };
    if reverse {
        five.extend(right.iter().map(symbol));
        three.extend(left.iter().rev().map(symbol));
    } else {
        five.extend(left.iter().rev().map(symbol));
        three.extend(right.iter().map(symbol));
    }
}

/// What a byte of the read or of the reference is reported as: folded to
/// uppercase, and for a reverse-strand read complemented.
///
/// Tables and not branches, here and below: which base comes next cannot be
/// foreseen, so a branch on it is often guessed wrong, and that is where the
/// samples showed most of the time of a column to go
/// (`docs/decisions/0007-speed.md`).
pub(super) const REPORTED: [[u8; 256]; 2] = {
    let mut reported = [[0; 256]; 2];
    let mut byte = 0;
    while byte < 256 {
        let folded = (byte as u8).to_ascii_uppercase();
        reported[0][byte] = folded;
        reported[1][byte] = complement(folded);
        byte += 1;
    }
    reported
};

/// A base in either case as a number: `A`, `C`, `G`, `T` are 0 to 3, anything
/// else is [`NO_BASE`], and so is a neighbour that is not known.
const CLASS: [u8; 256] = {
    let mut class = [NO_BASE; 256];
    let bases = *b"ACGT";
    let mut index = 0;
    while index < bases.len() {
        class[bases[index] as usize] = index as u8;
        class[bases[index].to_ascii_lowercase() as usize] = index as u8;
        index += 1;
    }
    class
};

const C: u8 = 1;
const G: u8 = 2;
const NO_BASE: u8 = 4;

/// Class of a neighbour that may not be known.
#[inline]
fn class_of(base: Option<u8>) -> u8 {
    base.map_or(NO_BASE, |base| CLASS[base as usize])
}

/// Context of a reference base of class `base`, given the class of the
/// neighbour that decides it: the base after a C, the base before a G.
const fn context(base: u8, neighbour: u8) -> Context {
    let partner = match base {
        C => G,
        G => C,
        _ => return Context::None,
    };
    if neighbour == partner {
        Context::CpG
    } else if neighbour < NO_BASE {
        Context::NonCpG
    } else {
        Context::Unknown
    }
}

/// [`context`] for every base and neighbour, at `base << 3 | neighbour`.
const CONTEXTS: [Context; 64] = {
    let mut contexts = [Context::None; 64];
    let mut base = 0;
    while base <= NO_BASE {
        let mut neighbour = 0;
        while neighbour <= NO_BASE {
            contexts[(base << 3 | neighbour) as usize] = context(base, neighbour);
            neighbour += 1;
        }
        base += 1;
    }
    contexts
};

/// The reference base that follows index `end - 1` on the reference, looking
/// through the operations that come next.
fn base_after(rest: &[CigarOp], reference: &AlignedReference<'_>, end: usize) -> Option<u8> {
    for op in rest.iter().filter(|op| op.len > 0) {
        match op.kind {
            CigarKind::Skip => return None,
            kind if kind.consumes_reference() => {
                return Some(reference.bases[end]);
            }
            _ => {}
        }
    }
    reference.after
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
        let reported = &REPORTED[usize::from(reverse)];
        let reach = Reach::new(sink.window(), molecule);
        // `before` is the number of molecule bases left of a position, in stored orientation.
        let base_positions = |before: u32| {
            let (near, far) = (before, molecule - 1 - before);
            if reverse { (far, near) } else { (near, far) }
        };

        let mut before = shape.hard_clipped_left as u32;
        let (mut read_index, mut reference_index) = (0usize, 0usize);
        let mut previous = class_of(reference.before);
        let mut mismatches = 0u32;

        for (i, op) in record.cigar.iter().enumerate() {
            let len = op.len as usize;
            match op.kind {
                CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                    let bases = &reference.bases[reference_index..reference_index + len];
                    let read = &record.sequence[read_index..read_index + len];
                    let end = reference_index + len;
                    let after = class_of(base_after(&record.cigar[i + 1..], reference, end));
                    let (head, tail) = reach.of(before, op.len);
                    // Out of reach of both ends, a column is only compared.
                    mismatches += mismatches_of(&read[head..tail], &bases[head..tail]);
                    for j in (0..head).chain(tail..len) {
                        let (base, read_base) = (bases[j], read[j]);
                        let class = CLASS[base as usize];
                        let neighbour = if class == G {
                            if j > 0 {
                                CLASS[bases[j - 1] as usize]
                            } else {
                                previous
                            }
                        } else if j + 1 < len {
                            CLASS[bases[j + 1] as usize]
                        } else {
                            after
                        };
                        mismatches += u32::from(is_mismatch(read_base, base));
                        let (pos5, pos3) = base_positions(before + j as u32);
                        sink.column(&Column {
                            strand,
                            kind: ColumnKind::Aligned,
                            pos5,
                            pos3,
                            reference: reported[base as usize],
                            read: reported[read_base as usize],
                            quality: record.qualities.get(read_index + j).copied(),
                            context: CONTEXTS[usize::from(class << 3 | neighbour) & 63],
                        });
                    }
                    if let Some(&last) = bases.last() {
                        previous = CLASS[last as usize];
                    }
                    reference_index = end;
                    read_index += len;
                    before += op.len;
                }
                CigarKind::Deletion => {
                    let bases = &reference.bases[reference_index..reference_index + len];
                    let end = reference_index + len;
                    let (pos5, pos3) = if reverse {
                        (molecule - before, before)
                    } else {
                        (before, molecule - before)
                    };
                    if reach.holds(pos5, pos3) {
                        let after = class_of(base_after(&record.cigar[i + 1..], reference, end));
                        for (j, &base) in bases.iter().enumerate() {
                            let class = CLASS[base as usize];
                            let neighbour = if class == G {
                                if j > 0 {
                                    CLASS[bases[j - 1] as usize]
                                } else {
                                    previous
                                }
                            } else if j + 1 < len {
                                CLASS[bases[j + 1] as usize]
                            } else {
                                after
                            };
                            sink.column(&Column {
                                strand,
                                kind: ColumnKind::Deletion,
                                pos5,
                                pos3,
                                reference: reported[base as usize],
                                read: GAP,
                                quality: None,
                                context: CONTEXTS[usize::from(class << 3 | neighbour) & 63],
                            });
                        }
                    }
                    if let Some(&last) = bases.last() {
                        previous = CLASS[last as usize];
                    }
                    reference_index = end;
                }
                CigarKind::Insertion | CigarKind::SoftClip => {
                    let (kind, facing) = if op.kind == CigarKind::Insertion {
                        (ColumnKind::Insertion, GAP)
                    } else {
                        (ColumnKind::SoftClip, CLIP)
                    };
                    let (head, tail) = reach.of(before, op.len);
                    for j in (0..head).chain(tail..len) {
                        let (pos5, pos3) = base_positions(before + j as u32);
                        sink.column(&Column {
                            strand,
                            kind,
                            pos5,
                            pos3,
                            reference: facing,
                            read: reported[record.sequence[read_index + j] as usize],
                            quality: record.qualities.get(read_index + j).copied(),
                            context: Context::None,
                        });
                    }
                    read_index += len;
                    before += op.len;
                }
                CigarKind::Skip => previous = NO_BASE,
                CigarKind::HardClip | CigarKind::Pad => {}
            }
        }

        let edit_distance = mismatches + shape.inserted as u32 + shape.deleted as u32;
        sink.read(&shape.summary(record.strand(), molecule, edit_distance));
        Ok(())
    }
}

/// Whether a read base does not match the reference base under it: only two
/// equal bases out of `A`, `C`, `G`, `T`, in either case, are a match.
#[inline]
fn is_mismatch(read: u8, base: u8) -> bool {
    let read = CLASS[read as usize];
    read == NO_BASE || read != CLASS[base as usize]
}

/// How many bases of `read` do not match the base of `bases` under them.
///
/// What [`is_mismatch`] says of each pair, worked out from the bytes without
/// a table, which the compiler turns into operations on sixteen bases at a
/// time: clearing one bit folds a letter to uppercase, and no other byte
/// becomes one of the four letters by it.
fn mismatches_of(read: &[u8], bases: &[u8]) -> u32 {
    const FOLD: u8 = !0x20;
    let mut mismatches = 0;
    // In pieces, so that the sum of a piece fits the eight bits it is made in.
    for (read, bases) in read.chunks(128).zip(bases.chunks(128)) {
        let matches: u8 = read
            .iter()
            .zip(bases)
            .map(|(&read, &base)| {
                let read = read & FOLD;
                let is_base = (read == b'A') | (read == b'C') | (read == b'G') | (read == b'T');
                u8::from(is_base & (read == base & FOLD))
            })
            .sum();
        mismatches += read.len() as u32 - u32::from(matches);
    }
    mismatches
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::view::testing::{Collect, from_five_prime, record, walk};

    #[test]
    fn flanks_are_taken_in_molecule_order_and_not_at_clipped_ends() {
        let text = |symbols: &[Symbol]| -> String {
            symbols.iter().map(|symbol| symbol.to_char()).collect()
        };
        let reference = AlignedReference {
            left: b"acgN",
            right: b"TTGr-",
            ..AlignedReference::new(b"AAAA")
        };
        let (mut five, mut three) = (Vec::new(), Vec::new());
        let mut both = |cigar: &str, reverse: bool| {
            flanks(
                &record(cigar, "AAAA", reverse),
                &reference,
                &mut five,
                &mut three,
            );
            (text(&five), text(&three))
        };
        // Forward: before the 5' end from the base next to it outwards, folded
        // to uppercase; anything not a base is N.
        assert_eq!(both("4M", false), ("NGCA".into(), "TTGNN".into()));
        // Reverse: the right side is before the 5' end, complemented.
        assert_eq!(both("4M", true), ("AACNN".into(), "NCGT".into()));
        assert_eq!(both("1S3M", false), (String::new(), "TTGNN".into()));
        assert_eq!(both("3M1H", false), ("NGCA".into(), String::new()));
        assert_eq!(both("1S3M", true), ("AACNN".into(), String::new()));
        assert_eq!(both("1H2M1S", true), (String::new(), String::new()));
    }

    fn contexts(sink: &Collect) -> Vec<Context> {
        let mut columns = sink.columns.clone();
        columns.sort_by_key(|c| c.pos5);
        columns.iter().map(|c| c.context).collect()
    }

    #[test]
    fn mismatches_are_counted_as_one_by_one() {
        // Every pair of bytes, in runs of every length up to a few hundred.
        let pairs: Vec<(u8, u8)> = (0..=255u8)
            .flat_map(|read| (0..=255u8).map(move |base| (read, base)))
            .collect();
        let (read, bases): (Vec<u8>, Vec<u8>) = pairs.into_iter().unzip();
        let one_by_one = |read: &[u8], bases: &[u8]| {
            read.iter()
                .zip(bases)
                .filter(|&(&read, &base)| is_mismatch(read, base))
                .count() as u32
        };
        assert_eq!(mismatches_of(&read, &bases), one_by_one(&read, &bases));
        // Four letters, each in two cases on either side.
        assert_eq!(mismatches_of(&read, &bases), 65_536 - 16);
        for (start, len) in (0..600).map(|n| (n * 97, n)) {
            let (read, bases) = (&read[start..start + len], &bases[start..start + len]);
            assert_eq!(mismatches_of(read, bases), one_by_one(read, bases));
        }
        assert_eq!(mismatches_of(b"ACGTacgtNn-", b"acgtACGTNn-"), 3);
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
        assert_eq!((summary.length, summary.edit_distance), (Some(9), 0));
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
            left: b"c",
            right: b"T",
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
