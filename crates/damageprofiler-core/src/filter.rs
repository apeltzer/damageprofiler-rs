//! Which reads and bases `profile` counts.
//!
//! A [`ReadFilter`] leaves reads out by their flags, mapping quality, name
//! and length, before their bases are looked up, and with a lowest base
//! quality it keeps the bases below it out of the counts ([`Masked`]). Each
//! read that is left out is counted under the first [`Reason`] that applies,
//! in the order of [`Reason::ALL`].

use std::fmt;

use crate::record::{CigarKind, Flags, Record};
use crate::view::{Column, EventSink, ReadSummary};

/// The twelve SAM flags: the name in the summary file, the bit, and the name
/// that samtools gives it. The first five are those that keep a read out
/// unless `--exclude-flags` says otherwise.
pub const FLAGS: [(&str, u16, &str); 12] = [
    ("unmapped", Flags::UNMAPPED, "UNMAP"),
    ("secondary", Flags::SECONDARY, "SECONDARY"),
    ("supplementary", Flags::SUPPLEMENTARY, "SUPPLEMENTARY"),
    ("qc_fail", Flags::QC_FAIL, "QCFAIL"),
    ("duplicate", Flags::DUPLICATE, "DUP"),
    ("paired", Flags::PAIRED, "PAIRED"),
    ("proper_pair", Flags::PROPER_PAIR, "PROPER_PAIR"),
    ("mate_unmapped", Flags::MATE_UNMAPPED, "MUNMAP"),
    ("reverse", Flags::REVERSE, "REVERSE"),
    ("mate_reverse", Flags::MATE_REVERSE, "MREVERSE"),
    ("first", Flags::FIRST, "READ1"),
    ("last", Flags::LAST, "READ2"),
];

/// The flags that keep a read out unless `--exclude-flags` is given.
pub const DEFAULT_EXCLUDED: u16 =
    Flags::UNMAPPED | Flags::SECONDARY | Flags::SUPPLEMENTARY | Flags::QC_FAIL | Flags::DUPLICATE;

/// All bits that are flags.
const ALL_FLAGS: u16 = 0xfff;

/// The highest base quality that SAM can hold.
pub const MAX_BASE_QUALITY: u8 = 93;

/// Why a read was left out.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Reason {
    /// It has an excluded flag, the one of [`FLAGS`] at this index.
    Flag(usize),
    /// It lacks one of the required flags.
    WithoutRequiredFlags,
    /// Its mapping quality is below the lowest that is counted.
    MappingQuality,
    /// It is not a merged read.
    NotMerged,
    /// Its length is outside the lengths that are counted.
    Length,
    /// It has no base qualities, so its bases cannot be checked against the
    /// lowest base quality.
    NoBaseQualities,
}

/// The number of reasons: one per flag and five others.
pub const REASONS: usize = FLAGS.len() + 5;

impl Reason {
    /// Every reason, in the order in which they are checked and written.
    pub const ALL: [Self; REASONS] = [
        Self::Flag(0),
        Self::Flag(1),
        Self::Flag(2),
        Self::Flag(3),
        Self::Flag(4),
        Self::Flag(5),
        Self::Flag(6),
        Self::Flag(7),
        Self::Flag(8),
        Self::Flag(9),
        Self::Flag(10),
        Self::Flag(11),
        Self::WithoutRequiredFlags,
        Self::MappingQuality,
        Self::NotMerged,
        Self::Length,
        Self::NoBaseQualities,
    ];

    /// The place of the reason in [`Reason::ALL`].
    pub const fn index(self) -> usize {
        match self {
            Self::Flag(index) => index,
            Self::WithoutRequiredFlags => FLAGS.len(),
            Self::MappingQuality => FLAGS.len() + 1,
            Self::NotMerged => FLAGS.len() + 2,
            Self::Length => FLAGS.len() + 3,
            Self::NoBaseQualities => FLAGS.len() + 4,
        }
    }

    /// The name of the reason in the summary file.
    pub const fn name(self) -> &'static str {
        match self {
            Self::Flag(index) => FLAGS[index].0,
            Self::WithoutRequiredFlags => "without_required_flags",
            Self::MappingQuality => "mapping_quality",
            Self::NotMerged => "not_merged",
            Self::Length => "length",
            Self::NoBaseQualities => "no_base_qualities",
        }
    }
}

/// What a set of flags given on the command line does not say.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FlagsError(String);

impl fmt::Display for FlagsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "`{}` is not a set of flags: give a number, such as 3844 or 0xf04, or names \
             separated by commas, such as secondary,duplicate",
            self.0
        )
    }
}

impl std::error::Error for FlagsError {}

/// Reads a set of flags as samtools takes them: a number, decimal or
/// hexadecimal with `0x`, or names separated by commas, those of [`FLAGS`]
/// in either form and in any case. An empty text is no flag.
///
/// # Errors
///
/// A text that is neither, a number with bits that are no flag, and a
/// decimal number with a leading zero, which samtools would read as octal.
pub fn parse_flags(text: &str) -> Result<u16, FlagsError> {
    let error = || FlagsError(text.to_owned());
    let text_trimmed = text.trim();
    if text_trimmed.is_empty() {
        return Ok(0);
    }
    if text_trimmed.starts_with(|c: char| c.is_ascii_digit()) {
        let value = if let Some(hex) = text_trimmed
            .strip_prefix("0x")
            .or_else(|| text_trimmed.strip_prefix("0X"))
        {
            u32::from_str_radix(hex, 16).map_err(|_| error())?
        } else if text_trimmed.len() > 1 && text_trimmed.starts_with('0') {
            return Err(error());
        } else {
            text_trimmed.parse::<u32>().map_err(|_| error())?
        };
        return u16::try_from(value)
            .ok()
            .filter(|bits| bits & !ALL_FLAGS == 0)
            .ok_or_else(error);
    }
    let mut bits = 0;
    for name in text_trimmed.split(',') {
        let name = name.trim();
        let (_, bit, _) = FLAGS
            .iter()
            .find(|(ours, _, samtools)| {
                name.eq_ignore_ascii_case(ours) || name.eq_ignore_ascii_case(samtools)
            })
            .ok_or_else(error)?;
        bits |= bit;
    }
    Ok(bits)
}

/// The names of the flags of `bits`, in the order of [`FLAGS`].
pub fn flag_names(bits: u16) -> Vec<&'static str> {
    FLAGS
        .iter()
        .filter(|(_, bit, _)| bits & bit != 0)
        .map(|(name, _, _)| *name)
        .collect()
}

/// A filter that cannot let a read through.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FilterError {
    /// Unmapped reads are never counted.
    UnmappedRequired,
    /// A flag is both required and excluded.
    RequiredAndExcluded(Vec<&'static str>),
    /// The shortest length is above the longest.
    Lengths {
        /// The shortest length counted.
        min: u32,
        /// The longest length counted.
        max: u32,
    },
    /// A base quality above what SAM can hold.
    BaseQuality(u8),
}

impl fmt::Display for FilterError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnmappedRequired => {
                f.write_str("--require-flags unmapped: unmapped reads are never counted")
            }
            Self::RequiredAndExcluded(names) => write!(
                f,
                "--require-flags names {}, which --exclude-flags leaves out: no read would be counted",
                names.join(",")
            ),
            Self::Lengths { min, max } => write!(
                f,
                "--min-length {min} is above --max-length {max}: no read would be counted"
            ),
            Self::BaseQuality(quality) => write!(
                f,
                "--min-baseq {quality} is above {MAX_BASE_QUALITY}, the highest base quality of SAM"
            ),
        }
    }
}

impl std::error::Error for FilterError {}

/// Which reads, and which of their bases, are counted.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ReadFilter {
    /// A read with any of these flags is left out. Unmapped reads always
    /// are: they have no alignment to count.
    pub excluded_flags: u16,
    /// A read without all of these flags is left out.
    pub required_flags: u16,
    /// A read with a lower mapping quality is left out. A read whose mapping
    /// quality is not available (255) is not, as with `samtools view -q`.
    pub min_mapping_quality: u8,
    /// Only reads merged from a pair are counted: those whose names begin
    /// with `M_` or `MT_`, as AdapterRemoval 2 names them.
    pub only_merged: bool,
    /// A shorter read is left out. The length is that of the molecule, as
    /// `lengths.tsv` has it.
    pub min_length: Option<u32>,
    /// A longer read is left out.
    pub max_length: Option<u32>,
    /// A read base below this quality is not counted, nor is the reference
    /// base it is aligned to; a read without qualities is left out. 0 counts
    /// every base.
    pub min_base_quality: u8,
}

impl Default for ReadFilter {
    fn default() -> Self {
        Self::DEFAULT
    }
}

impl ReadFilter {
    /// What `profile` counts unless told otherwise: every read without one
    /// of the flags of [`DEFAULT_EXCLUDED`], and every base.
    pub const DEFAULT: Self = Self {
        excluded_flags: DEFAULT_EXCLUDED,
        required_flags: 0,
        min_mapping_quality: 0,
        only_merged: false,
        min_length: None,
        max_length: None,
        min_base_quality: 0,
    };

    /// The filter, checked: unmapped reads are added to the excluded flags,
    /// and a filter that no read can pass is an error.
    ///
    /// # Errors
    ///
    /// See [`FilterError`].
    pub fn checked(mut self) -> Result<Self, FilterError> {
        self.excluded_flags |= Flags::UNMAPPED;
        if self.required_flags & Flags::UNMAPPED != 0 {
            return Err(FilterError::UnmappedRequired);
        }
        let both = self.required_flags & self.excluded_flags;
        if both != 0 {
            return Err(FilterError::RequiredAndExcluded(flag_names(both)));
        }
        if let (Some(min), Some(max)) = (self.min_length, self.max_length)
            && min > max
        {
            return Err(FilterError::Lengths { min, max });
        }
        if self.min_base_quality > MAX_BASE_QUALITY {
            return Err(FilterError::BaseQuality(self.min_base_quality));
        }
        Ok(self)
    }

    /// Why `record` is left out, if it is: the first reason of
    /// [`Reason::ALL`] that applies.
    pub fn reason(&self, record: &Record) -> Option<Reason> {
        self.reason_measured(record, || Some(molecule_length(record)))
    }

    /// Why `record` is left out, if it is, with the length of its molecule
    /// from `length`, which the length filters ask for; `None` is a length
    /// that is not known, which they do not let through.
    pub fn reason_measured(
        &self,
        record: &Record,
        length: impl FnOnce() -> Option<u64>,
    ) -> Option<Reason> {
        if record.flags.0 & self.excluded_flags != 0 {
            let index = FLAGS
                .iter()
                .position(|(_, bit, _)| record.flags.0 & self.excluded_flags & bit != 0)?;
            return Some(Reason::Flag(index));
        }
        if !record.flags.has(self.required_flags) {
            return Some(Reason::WithoutRequiredFlags);
        }
        if record
            .mapping_quality
            .is_some_and(|quality| quality < self.min_mapping_quality)
        {
            return Some(Reason::MappingQuality);
        }
        if self.only_merged && !is_merged(&record.name) {
            return Some(Reason::NotMerged);
        }
        if self.min_length.is_some() || self.max_length.is_some() {
            let Some(length) = length() else {
                return Some(Reason::Length);
            };
            if self.min_length.is_some_and(|min| length < u64::from(min))
                || self.max_length.is_some_and(|max| length > u64::from(max))
            {
                return Some(Reason::Length);
            }
        }
        if self.min_base_quality > 0 && record.qualities.is_empty() {
            return Some(Reason::NoBaseQualities);
        }
        None
    }

    /// Whether a reason can leave a read out under this filter.
    pub const fn checks(&self, reason: Reason) -> bool {
        match reason {
            Reason::Flag(index) => self.excluded_flags & FLAGS[index].1 != 0,
            Reason::WithoutRequiredFlags => self.required_flags != 0,
            Reason::MappingQuality => self.min_mapping_quality > 0,
            Reason::NotMerged => self.only_merged,
            Reason::Length => self.min_length.is_some() || self.max_length.is_some(),
            Reason::NoBaseQualities => self.min_base_quality > 0,
        }
    }
}

/// Whether a read was merged from a pair, by the prefix AdapterRemoval 2
/// gives it: `M_`, or `MT_` when it was trimmed after merging.
pub fn is_merged(name: &[u8]) -> bool {
    name.starts_with(b"M_") || name.starts_with(b"MT_")
}

/// The length of the molecule: the bases of the record and those clipped
/// off it, as the native view counts it. Without a CIGAR, the bases of the
/// record.
fn molecule_length(record: &Record) -> u64 {
    if record.cigar.is_empty() {
        return record.sequence.len() as u64;
    }
    record
        .cigar
        .iter()
        .filter(|op| {
            matches!(
                op.kind,
                CigarKind::Match
                    | CigarKind::Insertion
                    | CigarKind::SoftClip
                    | CigarKind::HardClip
                    | CigarKind::SequenceMatch
                    | CigarKind::SequenceMismatch
            )
        })
        .map(|op| u64::from(op.len))
        .sum()
}

/// A sink that passes on only the columns whose read base has at least a
/// given quality. A column without a quality is passed on: a deletion, which
/// has no read base, and a base of a read without qualities.
pub struct Masked<S> {
    /// Where the columns go.
    pub sink: S,
    /// The lowest base quality passed on.
    pub min_base_quality: u8,
}

impl<S: EventSink> EventSink for Masked<S> {
    #[inline(always)]
    fn column(&mut self, column: &Column) {
        if column
            .quality
            .is_some_and(|quality| quality < self.min_base_quality)
        {
            return;
        }
        self.sink.column(column);
    }

    #[inline]
    fn read(&mut self, summary: &ReadSummary) {
        self.sink.read(summary);
    }

    #[inline]
    fn window(&self) -> Option<u32> {
        self.sink.window()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::record::CigarOp;
    use crate::view::GAP;

    #[test]
    fn flags_are_numbers_or_names() {
        assert_eq!(parse_flags("3844"), Ok(DEFAULT_EXCLUDED));
        assert_eq!(parse_flags("0xf04"), Ok(DEFAULT_EXCLUDED));
        assert_eq!(parse_flags("0XF04"), Ok(DEFAULT_EXCLUDED));
        assert_eq!(
            parse_flags("unmapped,secondary,supplementary,qc_fail,duplicate"),
            Ok(DEFAULT_EXCLUDED)
        );
        assert_eq!(
            parse_flags("UNMAP, SECONDARY,supplementary,QCFAIL,dup"),
            Ok(DEFAULT_EXCLUDED)
        );
        assert_eq!(parse_flags("read1,PROPER_PAIR"), Ok(0x42));
        assert_eq!(parse_flags(""), Ok(0));
        assert_eq!(parse_flags("0"), Ok(0));
        for wrong in ["0x1000", "4096", "010", "dup,", "unmaped", "-4", "0xg"] {
            assert!(parse_flags(wrong).is_err(), "{wrong}");
        }
        assert_eq!(flag_names(DEFAULT_EXCLUDED).len(), 5);
        assert_eq!(flag_names(0x42), ["proper_pair", "first"]);
    }

    #[test]
    fn every_reason_has_its_place() {
        for (index, reason) in Reason::ALL.into_iter().enumerate() {
            assert_eq!(reason.index(), index);
        }
        let names: std::collections::BTreeSet<&str> =
            Reason::ALL.iter().map(|reason| reason.name()).collect();
        assert_eq!(names.len(), REASONS);
    }

    #[test]
    fn a_filter_that_no_read_passes_is_refused() {
        let with = |change: fn(&mut ReadFilter)| {
            let mut filter = ReadFilter::DEFAULT;
            change(&mut filter);
            filter.checked()
        };
        assert_eq!(
            with(|filter| filter.excluded_flags = 0).map(|f| f.excluded_flags),
            Ok(Flags::UNMAPPED)
        );
        assert_eq!(
            with(|filter| filter.required_flags = Flags::UNMAPPED),
            Err(FilterError::UnmappedRequired)
        );
        assert_eq!(
            with(|filter| filter.required_flags = Flags::DUPLICATE | Flags::PAIRED),
            Err(FilterError::RequiredAndExcluded(vec!["duplicate"]))
        );
        assert_eq!(
            with(|filter| {
                filter.min_length = Some(50);
                filter.max_length = Some(49);
            }),
            Err(FilterError::Lengths { min: 50, max: 49 })
        );
        assert!(
            with(|filter| {
                filter.min_length = Some(50);
                filter.max_length = Some(50);
            })
            .is_ok()
        );
        assert_eq!(
            with(|filter| filter.min_base_quality = 94),
            Err(FilterError::BaseQuality(94))
        );
    }

    #[test]
    fn a_read_is_left_out_for_the_first_reason() {
        let mut record = Record {
            name: b"M_read".to_vec(),
            mapping_quality: Some(20),
            cigar: vec![
                CigarOp::new(CigarKind::HardClip, 2),
                CigarOp::new(CigarKind::SoftClip, 3),
                CigarOp::new(CigarKind::Match, 30),
                CigarOp::new(CigarKind::Deletion, 4),
                CigarOp::new(CigarKind::Insertion, 1),
                CigarOp::new(CigarKind::Match, 6),
            ],
            sequence: vec![b'A'; 40],
            qualities: vec![30; 40],
            ..Record::default()
        };
        let filter = ReadFilter {
            excluded_flags: DEFAULT_EXCLUDED | Flags::PAIRED,
            required_flags: Flags::REVERSE,
            min_mapping_quality: 20,
            only_merged: true,
            min_length: Some(42),
            max_length: Some(42),
            min_base_quality: 30,
        };
        record.flags = Flags(Flags::REVERSE);
        // 2 + 3 + 30 + 1 + 6 bases: the deletion is not part of the molecule.
        assert_eq!(molecule_length(&record), 42);
        assert_eq!(filter.reason(&record), None);

        record.flags = Flags(Flags::REVERSE | Flags::PAIRED | Flags::DUPLICATE);
        assert_eq!(filter.reason(&record), Some(Reason::Flag(4)));
        record.flags = Flags(Flags::REVERSE | Flags::PAIRED);
        assert_eq!(filter.reason(&record), Some(Reason::Flag(5)));
        record.flags = Flags(0);
        assert_eq!(filter.reason(&record), Some(Reason::WithoutRequiredFlags));
        record.flags = Flags(Flags::REVERSE);
        record.mapping_quality = Some(19);
        assert_eq!(filter.reason(&record), Some(Reason::MappingQuality));
        record.mapping_quality = None;
        assert_eq!(filter.reason(&record), None, "255 is not available");
        record.name = b"read".to_vec();
        assert_eq!(filter.reason(&record), Some(Reason::NotMerged));
        record.name = b"MT_read".to_vec();
        assert_eq!(filter.reason(&record), None);
        record.cigar[0].len = 1;
        assert_eq!(filter.reason(&record), Some(Reason::Length));
        record.cigar[0].len = 3;
        assert_eq!(filter.reason(&record), Some(Reason::Length));
        record.cigar[0].len = 2;
        record.qualities.clear();
        assert_eq!(filter.reason(&record), Some(Reason::NoBaseQualities));
        assert_eq!(ReadFilter::DEFAULT.reason(&record), None);
    }

    #[test]
    fn bases_below_the_quality_are_not_passed_on() {
        #[derive(Default)]
        struct Seen(Vec<(u8, Option<u8>)>);
        impl EventSink for Seen {
            fn column(&mut self, column: &Column) {
                self.0.push((column.read, column.quality));
            }
            fn read(&mut self, _: &ReadSummary) {}
        }
        let mut masked = Masked {
            sink: Seen::default(),
            min_base_quality: 20,
        };
        let column = |read: u8, quality: Option<u8>| Column {
            strand: crate::record::Strand::Forward,
            kind: crate::view::ColumnKind::Aligned,
            pos5: 0,
            pos3: 0,
            reference: b'C',
            read,
            quality,
            context: crate::view::Context::NonCpG,
        };
        for (read, quality) in [
            (b'T', Some(19)),
            (b'T', Some(20)),
            (GAP, None),
            (b'A', None),
            (b'G', Some(0)),
        ] {
            masked.column(&column(read, quality));
        }
        assert_eq!(masked.sink.0, [(b'T', Some(20)), (GAP, None), (b'A', None)]);
    }
}
