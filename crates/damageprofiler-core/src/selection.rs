//! Which reads are looked at: those on some of the reference sequences, those
//! that overlap some regions, or both.
//!
//! A read is in a [`Selection`] by where it is aligned and by nothing else:
//! its reference sequence, the position of its first aligned base, and the
//! number of reference positions that its alignment covers ([`Place`]).
//!
//! * With a list of reference sequences, a read is in if it is on one of
//!   them.
//! * With regions, a read is in if its alignment and a region have at least
//!   one reference position in common. Deleted and skipped positions belong
//!   to the alignment; clipped bases do not. An unmapped read that is placed
//!   with its mate covers the one position it is placed at, also when it has
//!   kept a CIGAR string, and so does a mapped read without one. A region
//!   without a position
//!   (start and end equal) is the place between two positions, and a read is
//!   in if its alignment covers the position before it and the one after it.
//!   This is how `samtools view -L` chooses.
//! * With both, a read has to be in by both.
//!
//! A read that is on no reference sequence is in no selection.
//!
//! The same rule decides whether the records come out of the input one after
//! the other or by way of an index, so an index changes how long a run takes
//! and not what it counts.

use std::collections::HashMap;
use std::io::{self, BufRead};

use crate::record::{Flags, Record};
use crate::source::Header;

/// How many names that the header does not have are kept to be shown.
const EXAMPLES: usize = 10;

/// Where a record is aligned.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Place {
    /// On no reference sequence, or at no position of one.
    Nowhere,
    /// On a reference sequence.
    On {
        /// The number of the reference sequence in the header.
        reference_id: u32,
        /// The first reference position of the alignment, starting at 0.
        start: u64,
        /// The position after its last. More than `start`: an alignment that
        /// covers no position counts as covering one.
        end: u64,
    },
}

impl Place {
    /// A place from what a record says: its flags, the number of its
    /// reference sequence, its position starting at 0, and the reference
    /// positions that its CIGAR string covers.
    ///
    /// The CIGAR string of an unmapped read says nothing: some programs
    /// leave the one of an alignment that they threw out. Such a read is at
    /// its one position, as for samtools.
    pub fn new(flags: Flags, reference_id: Option<u32>, position: Option<u64>, span: u64) -> Self {
        let span = if flags.is_unmapped() { 1 } else { span.max(1) };
        match (reference_id, position) {
            (Some(reference_id), Some(start)) => Self::On {
                reference_id,
                start,
                end: start.saturating_add(span),
            },
            _ => Self::Nowhere,
        }
    }

    /// The place of a decoded record.
    pub fn of(record: &Record) -> Self {
        Self::new(
            record.flags,
            record.reference_id,
            record.position,
            record.reference_span(),
        )
    }
}

/// A stretch of a reference sequence, as a line of a BED file gives it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Region {
    /// The name of the reference sequence.
    pub name: Vec<u8>,
    /// The first position, starting at 0.
    pub start: u64,
    /// The position after the last.
    pub end: u64,
}

/// Why a BED file or a list of names could not be used.
#[derive(Debug, thiserror::Error)]
pub enum SelectionError {
    /// The file could not be read.
    #[error(transparent)]
    Io(#[from] io::Error),
    /// A line of a BED file is not a region.
    #[error("line {line}: {what}")]
    Bed {
        /// The number of the line, starting at 1.
        line: u64,
        /// What is wrong with it.
        what: String,
    },
    /// Not one of the names is a reference sequence of the input.
    #[error(
        "{} a reference sequence of the input. {given} {} given, the first is `{example}`; \
         the input has {in_header}, the first is `{in_header_example}`",
        if *regions { "no region is on" } else { "no name is that of" },
        match (*regions, *given) {
            (false, 1) => "name was",
            (false, _) => "names were",
            (true, 1) => "name of a sequence was",
            (true, _) => "names of sequences were",
        }
    )]
    NoneKnown {
        /// Whether the names are those of regions, and not a list of names.
        regions: bool,
        /// How many different names were given.
        given: usize,
        /// One of them.
        example: String,
        /// How many reference sequences the header has.
        in_header: usize,
        /// The first of them.
        in_header_example: String,
    },
    /// Nothing was given to choose by.
    #[error("there is no {} in it", if *regions { "region" } else { "name" })]
    Empty {
        /// Whether regions were asked for, and not a list of names.
        regions: bool,
    },
}

/// Reads the regions of a BED file.
///
/// A line is the name of a reference sequence, the first position starting
/// at 0, and the position after the last, separated by tabs or blanks; what
/// follows on the line is not looked at. Empty lines and lines that begin
/// with `#`, `track` or `browser` are passed over. A region without a
/// position (start and end equal) is taken as it is: the place between two
/// positions.
pub fn read_bed(reader: impl BufRead) -> Result<Vec<Region>, SelectionError> {
    let mut regions = Vec::new();
    for (index, line) in reader.split(b'\n').enumerate() {
        let line = line?;
        let number = index as u64 + 1;
        let bad = |what: String| SelectionError::Bed { line: number, what };
        let mut fields = line
            .split(|byte| byte.is_ascii_whitespace())
            .filter(|field| !field.is_empty());
        let Some(name) = fields.next() else {
            continue;
        };
        if name.starts_with(b"#") || name == b"track" || name == b"browser" {
            continue;
        }
        let mut number_of = |what: &str| -> Result<u64, SelectionError> {
            let field = fields.next().ok_or_else(|| {
                bad(format!(
                    "a region is a name, a start and an end, and this line has no {what}"
                ))
            })?;
            std::str::from_utf8(field)
                .ok()
                .and_then(|text| text.parse().ok())
                .ok_or_else(|| {
                    bad(format!(
                        "the {what} `{}` is not a whole number",
                        String::from_utf8_lossy(field)
                    ))
                })
        };
        let start = number_of("start")?;
        let end = number_of("end")?;
        if end < start {
            return Err(bad(format!("the end {end} is before the start {start}")));
        }
        regions.push(Region {
            name: name.to_vec(),
            start,
            end,
        });
    }
    Ok(regions)
}

/// Reads a list of names, one on a line. Blanks around a name and empty lines
/// are passed over.
pub fn read_names(reader: impl BufRead) -> Result<Vec<Vec<u8>>, SelectionError> {
    let mut names = Vec::new();
    for line in reader.split(b'\n') {
        let line = line?;
        let name = line.trim_ascii();
        if !name.is_empty() {
            names.push(name.to_vec());
        }
    }
    Ok(names)
}

/// What is chosen of one reference sequence.
#[derive(Clone, Debug, PartialEq, Eq)]
enum Chosen {
    Nothing,
    Whole,
    /// Stretches in rising order that neither overlap nor touch. One whose
    /// start is its end is the place between two positions.
    Parts(Box<[(u64, u64)]>),
}

/// Names that were given and that the header of the input does not have.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct NotInHeader {
    /// The first of them, in the order they were given.
    pub examples: Vec<String>,
    /// How many different ones there are.
    pub names: usize,
}

/// The reads that are looked at.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Selection {
    /// For every reference sequence of the header.
    chosen: Vec<Chosen>,
    /// The reference sequences that were named, in the order of the header;
    /// `None` if none was named.
    references: Option<Vec<u32>>,
    /// Number of regions after those that overlap or touch were joined, and
    /// the positions in them; `None` if no region was given.
    regions: Option<(u64, u64)>,
    /// Names of reference sequences that the header does not have.
    pub unknown_references: NotInHeader,
    /// Names in regions that the header does not have.
    pub unknown_in_regions: NotInHeader,
}

/// The names that `header` does not have among `names`, and the numbers of
/// those it has.
pub(crate) fn look_up<'a>(
    header: &Header,
    names: impl Iterator<Item = &'a [u8]>,
    regions: bool,
) -> Result<(HashMap<&'a [u8], u32>, NotInHeader), SelectionError> {
    let by_name: HashMap<&[u8], u32> = header
        .references
        .iter()
        .enumerate()
        .rev()
        .filter_map(|(id, reference)| Some((reference.name.as_slice(), u32::try_from(id).ok()?)))
        .collect();
    let mut known = HashMap::new();
    let mut unknown: Vec<&[u8]> = Vec::new();
    let mut seen: HashMap<&[u8], ()> = HashMap::new();
    for name in names {
        if seen.insert(name, ()).is_some() {
            continue;
        }
        match by_name.get(name) {
            Some(&id) => {
                known.insert(name, id);
            }
            None => unknown.push(name),
        }
    }
    if known.is_empty() {
        let Some(example) = unknown.first() else {
            return Err(SelectionError::Empty { regions });
        };
        return Err(SelectionError::NoneKnown {
            regions,
            given: unknown.len(),
            example: String::from_utf8_lossy(example).into_owned(),
            in_header: header.references.len(),
            in_header_example: header.references.first().map_or_else(String::new, |first| {
                String::from_utf8_lossy(&first.name).into_owned()
            }),
        });
    }
    let not_in_header = NotInHeader {
        examples: unknown
            .iter()
            .take(EXAMPLES)
            .map(|name| String::from_utf8_lossy(name).into_owned())
            .collect(),
        names: unknown.len(),
    };
    Ok((known, not_in_header))
}

impl Selection {
    /// The reads on the reference sequences called `references`, if given,
    /// that overlap one of `regions`, if given.
    ///
    /// A name that the header does not have chooses nothing, and is reported
    /// in [`Selection::unknown_references`] or
    /// [`Selection::unknown_in_regions`].
    ///
    /// # Errors
    ///
    /// If a list is empty, or if not one name of a list is a reference
    /// sequence of the header: then no read could be chosen, and the likely
    /// reason is that the names are those of another reference.
    pub fn new(
        header: &Header,
        references: Option<&[Vec<u8>]>,
        regions: Option<&[Region]>,
    ) -> Result<Self, SelectionError> {
        let mut chosen = vec![
            if references.is_some() {
                Chosen::Nothing
            } else {
                Chosen::Whole
            };
            header.references.len()
        ];
        let mut unknown_references = NotInHeader::default();
        let mut named = None;
        if let Some(references) = references {
            let (known, unknown) = look_up(header, references.iter().map(Vec::as_slice), false)?;
            unknown_references = unknown;
            let mut ids: Vec<u32> = known.into_values().collect();
            ids.sort_unstable();
            for &id in &ids {
                chosen[id as usize] = Chosen::Whole;
            }
            named = Some(ids);
        }
        let mut unknown_in_regions = NotInHeader::default();
        let mut joined = None;
        if let Some(regions) = regions {
            let (known, unknown) = look_up(
                header,
                regions.iter().map(|region| region.name.as_slice()),
                true,
            )?;
            unknown_in_regions = unknown;
            let mut parts: Vec<Vec<(u64, u64)>> = vec![Vec::new(); header.references.len()];
            for region in regions {
                if let Some(&id) = known.get(region.name.as_slice()) {
                    parts[id as usize].push((region.start, region.end));
                }
            }
            let (mut number, mut positions) = (0, 0);
            for (chosen, mut parts) in chosen.iter_mut().zip(parts) {
                if *chosen == Chosen::Nothing {
                    continue;
                }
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
                *chosen = if joined.is_empty() {
                    Chosen::Nothing
                } else {
                    Chosen::Parts(joined.into_boxed_slice())
                };
            }
            joined = Some((number, positions));
        }
        Ok(Self {
            chosen,
            references: named,
            regions: joined,
            unknown_references,
            unknown_in_regions,
        })
    }

    /// Whether a record at `place` is one of the reads that are looked at.
    #[inline]
    pub fn holds(&self, place: Place) -> bool {
        let Place::On {
            reference_id,
            start,
            end,
        } = place
        else {
            return false;
        };
        match self.chosen.get(reference_id as usize) {
            None | Some(Chosen::Nothing) => false,
            Some(Chosen::Whole) => true,
            Some(Chosen::Parts(parts)) => {
                // The first stretch that ends after the start of the read is
                // the only one that can be the first to overlap it. A place
                // between two positions is overlapped by a read that starts
                // before it and ends after it, which is the same comparison.
                let first = parts.partition_point(|&(_, part_end)| part_end <= start);
                parts
                    .get(first)
                    .is_some_and(|&(part_start, _)| part_start < end)
            }
        }
    }

    /// The reference sequences that were named, by their numbers in the
    /// header and in its order; `None` if none was named.
    pub fn references(&self) -> Option<&[u32]> {
        self.references.as_deref()
    }

    /// The number of regions, with those joined that overlap or touch, and
    /// the number of positions in them; `None` if no region was given. Only
    /// regions on reference sequences that are chosen are counted.
    pub const fn regions(&self) -> Option<(u64, u64)> {
        self.regions
    }

    /// What is chosen, for looking it up in an index: the number of a
    /// reference sequence, and a stretch of it or `None` for all of it. In
    /// the order of the header and of the positions. A stretch whose start
    /// is its end is the place between two positions.
    pub fn stretches(&self) -> impl Iterator<Item = (u32, Option<(u64, u64)>)> + '_ {
        self.chosen.iter().enumerate().flat_map(
            |(id, chosen)| -> Box<dyn Iterator<Item = _> + '_> {
                let id = id as u32;
                match chosen {
                    Chosen::Nothing => Box::new(std::iter::empty()),
                    Chosen::Whole => Box::new(std::iter::once((id, None))),
                    Chosen::Parts(parts) => {
                        Box::new(parts.iter().map(move |&part| (id, Some(part))))
                    }
                }
            },
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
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

    fn on(reference_id: u32, start: u64, end: u64) -> Place {
        Place::On {
            reference_id,
            start,
            end,
        }
    }

    #[test]
    fn a_bed_file_is_read() {
        let text = b"# a comment\ntrack name=x\nbrowser position chr1:1-2\n\n\
                     chr1\t10\t20\n chr2  5 5\tname\t0\t+\r\nchr1\t0\t1\n";
        assert_eq!(
            read_bed(&text[..]).expect("regions"),
            [
                region("chr1", 10, 20),
                region("chr2", 5, 5),
                region("chr1", 0, 1)
            ]
        );
        assert!(read_bed(&b""[..]).expect("no regions").is_empty());
        // A last line without a line feed.
        assert_eq!(
            read_bed(&b"chr1\t1\t2"[..]).expect("a region"),
            [region("chr1", 1, 2)]
        );
    }

    #[test]
    fn a_line_that_is_no_region_is_named() {
        for (text, line, says) in [
            (&b"chr1\t10\n"[..], 1, "has no end"),
            (b"chr1\n", 1, "has no start"),
            (
                b"chr1\t1\t2\nchr1\tx\t5\n",
                2,
                "the start `x` is not a whole number",
            ),
            (b"chr1\t-1\t5\n", 1, "the start `-1` is not a whole number"),
            (b"chr1\t1\t2.5\n", 1, "the end `2.5` is not a whole number"),
            (b"\n\nchr1\t7\t3\n", 3, "the end 3 is before the start 7"),
        ] {
            match read_bed(text) {
                Err(SelectionError::Bed { line: found, what }) => {
                    assert_eq!(found, line, "{what}");
                    assert!(what.contains(says), "{what}");
                }
                other => panic!("{other:?}"),
            }
        }
    }

    #[test]
    fn names_are_read_one_on_a_line() {
        assert_eq!(
            read_names(&b"chr1\n\n  chr2 \r\nMT"[..]).expect("names"),
            [b"chr1".to_vec(), b"chr2".to_vec(), b"MT".to_vec()]
        );
    }

    #[test]
    fn places_are_made_from_what_a_record_says() {
        let mapped = Flags(16);
        assert_eq!(Place::new(mapped, Some(2), Some(10), 5), on(2, 10, 15));
        // An alignment that covers nothing covers the position it starts at.
        assert_eq!(Place::new(mapped, Some(2), Some(10), 0), on(2, 10, 11));
        // And so does an unmapped read, whatever its CIGAR string says.
        let unmapped = Flags(4 | 1 | 128);
        assert_eq!(Place::new(unmapped, Some(2), Some(10), 5), on(2, 10, 11));
        assert_eq!(Place::new(unmapped, Some(2), Some(10), 0), on(2, 10, 11));
        assert_eq!(Place::new(mapped, None, Some(10), 5), Place::Nowhere);
        assert_eq!(Place::new(mapped, Some(2), None, 5), Place::Nowhere);
        assert_eq!(
            Place::new(mapped, Some(0), Some(u64::MAX - 1), 5),
            on(0, u64::MAX - 1, u64::MAX)
        );
    }

    #[test]
    fn reads_on_the_named_sequences_are_held() {
        let header = header(&["chr1", "chr2", "chr3"]);
        let names = [b"chr3".to_vec(), b"chr1".to_vec(), b"chr3".to_vec()];
        let selection = Selection::new(&header, Some(&names), None).expect("a selection");
        assert_eq!(selection.references(), Some(&[0, 2][..]));
        assert_eq!(selection.regions(), None);
        assert!(selection.holds(on(0, 0, 1)));
        assert!(!selection.holds(on(1, 0, 1)));
        assert!(selection.holds(on(2, 999, 1100)));
        assert!(!selection.holds(on(3, 0, 1)));
        assert!(!selection.holds(Place::Nowhere));
        assert_eq!(
            selection.stretches().collect::<Vec<_>>(),
            [(0, None), (2, None)]
        );
    }

    #[test]
    fn reads_that_overlap_a_region_are_held() {
        let header = header(&["chr1", "chr2"]);
        let regions = [
            region("chr1", 100, 200),
            region("chr1", 300, 301),
            region("chr2", 0, 10),
        ];
        let selection = Selection::new(&header, None, Some(&regions)).expect("a selection");
        for (place, held) in [
            // Before, touching from the left, overlapping by one position.
            (on(0, 0, 99), false),
            (on(0, 50, 100), false),
            (on(0, 50, 101), true),
            // Inside, around, and at the right edge.
            (on(0, 150, 160), true),
            (on(0, 0, 1000), true),
            (on(0, 199, 250), true),
            (on(0, 200, 250), false),
            // The region of one position.
            (on(0, 299, 300), false),
            (on(0, 300, 301), true),
            (on(0, 301, 302), false),
            // Between two regions, and over both.
            (on(0, 200, 300), false),
            (on(0, 199, 301), true),
            // The other sequence.
            (on(1, 9, 10), true),
            (on(1, 10, 11), false),
            (Place::Nowhere, false),
        ] {
            assert_eq!(selection.holds(place), held, "{place:?}");
        }
        assert_eq!(selection.regions(), Some((3, 111)));
        assert_eq!(selection.references(), None);
    }

    #[test]
    fn regions_that_overlap_or_touch_are_joined() {
        let header = header(&["chr1"]);
        let regions = [
            region("chr1", 50, 60),
            region("chr1", 10, 20),
            region("chr1", 20, 30),
            region("chr1", 25, 28),
            region("chr1", 55, 70),
            // Without a position, in a region, at both ends of one, and apart.
            region("chr1", 15, 15),
            region("chr1", 10, 10),
            region("chr1", 70, 70),
            region("chr1", 40, 40),
        ];
        let selection = Selection::new(&header, None, Some(&regions)).expect("a selection");
        assert_eq!(selection.regions(), Some((3, 40)));
        assert_eq!(
            selection.stretches().collect::<Vec<_>>(),
            [
                (0, Some((10, 30))),
                (0, Some((40, 40))),
                (0, Some((50, 70)))
            ]
        );
        assert!(selection.holds(on(0, 29, 45)));
        assert!(!selection.holds(on(0, 9, 10)));
        assert!(!selection.holds(on(0, 70, 71)));
    }

    #[test]
    fn a_region_without_a_position_holds_the_reads_over_it() {
        let header = header(&["chr1"]);
        let regions = [
            region("chr1", 0, 0),
            region("chr1", 40, 40),
            region("chr1", 60, 61),
        ];
        let selection = Selection::new(&header, None, Some(&regions)).expect("a selection");
        assert_eq!(selection.regions(), Some((3, 1)));
        for (place, held) in [
            // Nothing is before the first position.
            (on(0, 0, 1), false),
            (on(0, 0, 30), false),
            // Up to the place, from it on, and over it.
            (on(0, 30, 40), false),
            (on(0, 39, 40), false),
            (on(0, 40, 41), false),
            (on(0, 40, 50), false),
            (on(0, 39, 41), true),
            (on(0, 0, 50), true),
            (on(0, 41, 60), false),
            (on(0, 41, 61), true),
        ] {
            assert_eq!(selection.holds(place), held, "{place:?}");
        }
    }

    #[test]
    fn both_together_hold_what_both_hold() {
        let header = header(&["chr1", "chr2", "chr3"]);
        let names = [b"chr1".to_vec(), b"chr3".to_vec()];
        let regions = [region("chr1", 10, 20), region("chr2", 10, 20)];
        let selection = Selection::new(&header, Some(&names), Some(&regions)).expect("a selection");
        assert!(selection.holds(on(0, 15, 16)));
        assert!(!selection.holds(on(0, 30, 31)));
        // In a region, but not on a named sequence.
        assert!(!selection.holds(on(1, 15, 16)));
        // On a named sequence that has no region.
        assert!(!selection.holds(on(2, 15, 16)));
        assert_eq!(selection.regions(), Some((1, 10)));
        assert_eq!(
            selection.stretches().collect::<Vec<_>>(),
            [(0, Some((10, 20)))]
        );
    }

    #[test]
    fn names_that_the_header_does_not_have_are_reported() {
        let header = header(&["chr1", "chr2"]);
        let names: Vec<Vec<u8>> = ["chr1", "1", "2", "1"]
            .iter()
            .map(|name| name.as_bytes().to_vec())
            .collect();
        let regions = [region("chr2", 0, 5), region("MT", 0, 5)];
        let selection = Selection::new(&header, Some(&names), Some(&regions)).expect("a selection");
        assert_eq!(
            selection.unknown_references,
            NotInHeader {
                examples: vec!["1".into(), "2".into()],
                names: 2
            }
        );
        assert_eq!(
            selection.unknown_in_regions,
            NotInHeader {
                examples: vec!["MT".into()],
                names: 1
            }
        );
        // Many of them: ten are kept.
        let many: Vec<Vec<u8>> = (0..25)
            .map(|number| format!("contig{number}").into_bytes())
            .chain([b"chr1".to_vec()])
            .collect();
        let selection = Selection::new(&header, Some(&many), None).expect("a selection");
        assert_eq!(selection.unknown_references.names, 25);
        assert_eq!(selection.unknown_references.examples.len(), 10);
        assert_eq!(selection.unknown_references.examples[0], "contig0");
    }

    #[test]
    fn names_of_another_reference_are_an_error() {
        let header = header(&["chr1", "chr2"]);
        let names = [b"1".to_vec(), b"2".to_vec()];
        let error = Selection::new(&header, Some(&names), None).expect_err("no such names");
        assert_eq!(
            error.to_string(),
            "no name is that of a reference sequence of the input. 2 names were given, the \
             first is `1`; the input has 2, the first is `chr1`"
        );
        let regions = [region("1", 0, 5), region("1", 7, 9)];
        let error = Selection::new(&header, None, Some(&regions)).expect_err("no such names");
        assert_eq!(
            error.to_string(),
            "no region is on a reference sequence of the input. 1 name of a sequence was \
             given, the first is `1`; the input has 2, the first is `chr1`"
        );
        let error = Selection::new(&header, Some(&[]), None).expect_err("no names");
        assert_eq!(error.to_string(), "there is no name in it");
        let error = Selection::new(&header, None, Some(&[])).expect_err("no regions");
        assert_eq!(error.to_string(), "there is no region in it");
    }

    #[test]
    fn a_name_that_the_header_has_twice_means_the_first() {
        let header = header(&["chr1", "chr1"]);
        let names = [b"chr1".to_vec()];
        let selection = Selection::new(&header, Some(&names), None).expect("a selection");
        assert_eq!(selection.references(), Some(&[0][..]));
    }
}
