//! Reference positions whose bases are taken as `N`, as `--mask-bed` names
//! them.
//!
//! A position of a BED file is counted as if the reference had an `N` there,
//! as `bedtools maskfasta` writes it and `samtools calmd` then gives it to
//! the `MD` tag: its substitutions, the CpG context of its neighbours, the
//! reference bases next to the molecules and the tables of mapDamage and
//! PMDtools all see an `N`. The edit distance and the identity of a read are
//! those of its alignment against the reference as it is: a mask says which
//! sites to leave out of the damage, not how well a read fits.

use crate::record::{CigarKind, Record};
use crate::selection::{NotInHeader, Region, SelectionError, look_up};
use crate::source::Header;
use crate::view::AlignedReference;

/// What a masked base is taken as.
const MASKED: u8 = b'N';

/// The masked stretches of every reference sequence of the input.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Mask {
    /// For every reference sequence of the header, its stretches, sorted,
    /// those that overlap or touch joined.
    parts: Vec<Box<[(u64, u64)]>>,
    /// The number of stretches after joining.
    regions: u64,
    /// The positions in them.
    positions: u64,
    /// Names in the regions that the header does not have.
    pub unknown: NotInHeader,
}

impl Mask {
    /// The positions of `regions` on the reference sequences of `header`.
    /// A name that the header does not have masks nothing, and is reported
    /// in [`Mask::unknown`].
    ///
    /// # Errors
    ///
    /// If there is no region, or if not one name is a reference sequence of
    /// the header: then nothing would be masked, and the likely reason is
    /// that the names are those of another reference.
    pub fn new(header: &Header, regions: &[Region]) -> Result<Self, SelectionError> {
        let (known, unknown) = look_up(
            header,
            regions.iter().map(|region| region.name.as_slice()),
            true,
        )?;
        let mut parts: Vec<Vec<(u64, u64)>> = vec![Vec::new(); header.references.len()];
        for region in regions {
            if let Some(&id) = known.get(region.name.as_slice())
                && region.end > region.start
            {
                parts[id as usize].push((region.start, region.end));
            }
        }
        let (mut number, mut positions) = (0, 0);
        let parts = parts
            .into_iter()
            .map(|mut parts| {
                parts.sort_unstable();
                let mut joined: Vec<(u64, u64)> = Vec::with_capacity(parts.len());
                for (start, end) in parts {
                    match joined.last_mut() {
                        Some(last) if start <= last.1 => last.1 = last.1.max(end),
                        _ => joined.push((start, end)),
                    }
                }
                number += joined.len() as u64;
                positions += joined.iter().map(|(start, end)| end - start).sum::<u64>();
                joined.into_boxed_slice()
            })
            .collect();
        Ok(Self {
            parts,
            regions: number,
            positions,
            unknown,
        })
    }

    /// The number of masked stretches, after those that overlap or touch
    /// were joined.
    pub const fn regions(&self) -> u64 {
        self.regions
    }

    /// The number of masked positions.
    pub const fn positions(&self) -> u64 {
        self.positions
    }

    /// The masked stretches of sequence `id` that overlap `start..end`.
    pub fn within(&self, id: u32, start: u64, end: u64) -> &[(u64, u64)] {
        let Some(parts) = self.parts.get(id as usize) else {
            return &[];
        };
        let first = parts.partition_point(|&(_, stop)| stop <= start);
        let last = parts.partition_point(|&(begin, _)| begin < end);
        &parts[first..last.max(first)]
    }
}

/// What masking did to a read.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Masking {
    /// Masked reference bases under the alignment, deleted ones included.
    pub bases: u32,
    /// Of those, aligned bases whose read base matched the reference base:
    /// the edit distance against the masked reference counts them as
    /// mismatches, which they are not.
    pub matches: u32,
}

/// The bases of a masked reference, kept from read to read.
#[derive(Clone, Debug, Default)]
pub struct MaskedBases {
    bases: Vec<u8>,
    left: Vec<u8>,
    right: Vec<u8>,
}

/// Whether two bases are a match by the rules of the edit distance: equal,
/// and one of `A`, `C`, `G` and `T`, in either case.
const fn same(read: u8, reference: u8) -> bool {
    let (read, reference) = (read.to_ascii_uppercase(), reference.to_ascii_uppercase());
    read == reference && matches!(read, b'A' | b'C' | b'G' | b'T')
}

/// Sets every base of `bases`, the first at position `start`, that lies in
/// one of `stretches` to [`MASKED`], and calls `masked` with its index first.
fn mark(bases: &mut [u8], start: u64, stretches: &[(u64, u64)], mut masked: impl FnMut(usize, u8)) {
    let end = start + bases.len() as u64;
    for &(begin, stop) in stretches {
        let (from, to) = (begin.max(start), stop.min(end));
        for position in from..to {
            let index = (position - start) as usize;
            masked(index, bases[index]);
            bases[index] = MASKED;
        }
    }
}

impl MaskedBases {
    /// `aligned`, the reference of `record`, which is aligned at `position`,
    /// with every base at a position of `stretches` taken as `N`: the bases
    /// under the alignment, those just beside it and those of the flanks.
    /// `stretches` are the masked stretches of the record's sequence, sorted,
    /// as [`Mask::within`] gives them.
    pub fn apply<'b>(
        &'b mut self,
        record: &Record,
        position: u64,
        aligned: &AlignedReference<'_>,
        stretches: &[(u64, u64)],
    ) -> (AlignedReference<'b>, Masking) {
        let mut masking = Masking::default();
        self.bases.clear();
        self.bases.extend_from_slice(aligned.bases);
        let (mut reference, mut index, mut read) = (position, 0_usize, 0_usize);
        for op in &record.cigar {
            let len = op.len as usize;
            match op.kind {
                CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                    let Some(bases) = self.bases.get_mut(index..index + len) else {
                        break;
                    };
                    let sequence = record.sequence.get(read..read + len).unwrap_or(&[]);
                    mark(bases, reference, stretches, |at, base| {
                        masking.bases += 1;
                        if sequence.get(at).is_some_and(|&read| same(read, base)) {
                            masking.matches += 1;
                        }
                    });
                    reference += u64::from(op.len);
                    index += len;
                    read += len;
                }
                CigarKind::Deletion => {
                    let Some(bases) = self.bases.get_mut(index..index + len) else {
                        break;
                    };
                    mark(bases, reference, stretches, |_, _| masking.bases += 1);
                    reference += u64::from(op.len);
                    index += len;
                }
                CigarKind::Skip => reference += u64::from(op.len),
                CigarKind::Insertion | CigarKind::SoftClip => read += len,
                CigarKind::HardClip | CigarKind::Pad => {}
            }
        }
        let end = position + record.reference_span();
        let inside = |at: u64| {
            stretches
                .iter()
                .any(|&(begin, stop)| begin <= at && at < stop)
        };
        let before = aligned.before.map(|base| {
            if position > 0 && inside(position - 1) {
                MASKED
            } else {
                base
            }
        });
        let after = aligned
            .after
            .map(|base| if inside(end) { MASKED } else { base });
        self.left.clear();
        self.left.extend_from_slice(aligned.left);
        let left_start = position.saturating_sub(self.left.len() as u64);
        mark(&mut self.left, left_start, stretches, |_, _| {});
        self.right.clear();
        self.right.extend_from_slice(aligned.right);
        mark(&mut self.right, end, stretches, |_, _| {});
        (
            AlignedReference {
                bases: &self.bases,
                before,
                after,
                left: &self.left,
                right: &self.right,
            },
            masking,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::record::parse_cigar;
    use crate::source::ReferenceInfo;

    fn header(names: &[&str]) -> Header {
        Header {
            references: names
                .iter()
                .map(|name| ReferenceInfo {
                    name: name.as_bytes().to_vec(),
                    length: 1000,
                })
                .collect(),
            read_groups: Vec::new(),
        }
    }

    fn region(name: &str, start: u64, end: u64) -> Region {
        Region {
            name: name.as_bytes().to_vec(),
            start,
            end,
        }
    }

    #[test]
    fn stretches_that_overlap_or_touch_are_joined_and_empty_ones_left_out() {
        let regions = [
            region("b", 30, 40),
            region("a", 10, 20),
            region("a", 15, 25),
            region("a", 25, 26),
            region("a", 50, 50),
            region("a", 60, 61),
            region("z", 1, 5),
        ];
        let mask = Mask::new(&header(&["a", "b"]), &regions).expect("a mask");
        assert_eq!(mask.within(0, 0, 1000), [(10, 26), (60, 61)]);
        assert_eq!(mask.within(1, 0, 1000), [(30, 40)]);
        assert_eq!((mask.regions(), mask.positions()), (3, 27));
        assert_eq!(
            (mask.unknown.names, mask.unknown.examples.as_slice()),
            (1, &["z".to_owned()][..])
        );
    }

    #[test]
    fn a_mask_of_no_known_name_or_of_nothing_is_an_error() {
        let none_known = Mask::new(&header(&["a"]), &[region("z", 1, 5)]);
        assert!(matches!(none_known, Err(SelectionError::NoneKnown { .. })));
        let empty = Mask::new(&header(&["a"]), &[]);
        assert!(matches!(empty, Err(SelectionError::Empty { .. })));
        // A region without a position is a region, and masks nothing.
        let between = Mask::new(&header(&["a"]), &[region("a", 5, 5)]).expect("a mask");
        assert_eq!((between.regions(), between.positions()), (0, 0));
        assert!(between.within(0, 0, 1000).is_empty());
    }

    #[test]
    fn within_gives_the_stretches_that_overlap_the_span() {
        let mask = Mask::new(&header(&["a"]), &[region("a", 10, 20), region("a", 30, 40)])
            .expect("a mask");
        assert!(mask.within(0, 0, 10).is_empty());
        assert_eq!(mask.within(0, 0, 11), [(10, 20)]);
        assert_eq!(mask.within(0, 19, 25), [(10, 20)]);
        assert!(mask.within(0, 20, 30).is_empty());
        assert_eq!(mask.within(0, 15, 35), [(10, 20), (30, 40)]);
        assert_eq!(mask.within(0, 39, 1000), [(30, 40)]);
        assert!(mask.within(0, 40, 1000).is_empty());
        assert!(mask.within(1, 0, 1000).is_empty());
    }

    #[test]
    fn bases_under_beside_and_around_the_alignment_are_masked() {
        // Two clipped bases, ACG on 100-102, an inserted A, TT deleted at
        // 103-104, a skip over 105-108 and TCA on 109-111: the alignment
        // ends before 112.
        let record = Record {
            cigar: parse_cigar(b"2S3M1I2D4N3M").expect("a CIGAR"),
            sequence: b"TTACGATCA".to_vec(),
            ..Record::default()
        };
        let aligned = AlignedReference {
            bases: b"ACCTTTCA",
            before: Some(b'G'),
            after: Some(b'T'),
            left: b"GGGGG",
            right: b"AAA",
        };
        // A stretch on the left flank, one over a match, a mismatch and a
        // deletion, one in the skip, and one over two matches and the base
        // after the alignment.
        let stretches = [(95, 98), (101, 104), (106, 107), (110, 113)];
        let mut masked = MaskedBases::default();
        let (reference, masking) = masked.apply(&record, 100, &aligned, &stretches);
        assert_eq!(reference.bases, b"ANNNTTNN");
        assert_eq!(reference.before, Some(b'G'));
        assert_eq!(reference.after, Some(b'N'));
        assert_eq!(reference.left, b"NNNGG");
        assert_eq!(reference.right, b"NAA");
        assert_eq!(
            masking,
            Masking {
                bases: 5,
                matches: 3
            }
        );
    }

    #[test]
    fn the_base_before_is_masked_and_nothing_else_outside_the_stretches() {
        let record = Record {
            cigar: parse_cigar(b"4M").expect("a CIGAR"),
            sequence: b"acgN".to_vec(),
            ..Record::default()
        };
        let aligned = AlignedReference {
            bases: b"ACGN",
            before: Some(b'C'),
            after: None,
            left: b"",
            right: b"",
        };
        let mut masked = MaskedBases::default();
        let (reference, masking) = masked.apply(&record, 10, &aligned, &[(9, 10), (12, 14)]);
        assert_eq!(reference.bases, b"ACNN");
        assert_eq!(reference.before, Some(b'N'));
        assert_eq!(reference.after, None);
        // A base of the read in lower case matches; an N matches nothing.
        assert_eq!(
            masking,
            Masking {
                bases: 2,
                matches: 1
            }
        );
        // At the start of the sequence there is no base before.
        let at_start = AlignedReference {
            before: None,
            ..aligned
        };
        let (reference, _) = masked.apply(&record, 0, &at_start, &[(0, 1)]);
        assert_eq!(reference.bases, b"NCGN");
        assert_eq!(reference.before, None);
        // Without a stretch, the reference is as it was.
        let (reference, masking) = masked.apply(&record, 10, &aligned, &[]);
        assert_eq!(reference.bases, b"ACGN");
        assert_eq!(reference.before, Some(b'C'));
        assert_eq!(masking, Masking::default());
    }
}
