//! The alignment record the engine works on.
//!
//! A [`Record`] owns its data and does not depend on the library that decoded
//! the file, so the counting code can be tested without files and the I/O
//! library stays replaceable (decision record 0001).

use std::fmt;

/// The SAM flag field.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct Flags(pub u16);

impl Flags {
    /// Template has several segments (0x1).
    pub const PAIRED: u16 = 0x1;
    /// Each segment properly aligned (0x2).
    pub const PROPER_PAIR: u16 = 0x2;
    /// Segment is unmapped (0x4).
    pub const UNMAPPED: u16 = 0x4;
    /// Next segment of the template is unmapped (0x8).
    pub const MATE_UNMAPPED: u16 = 0x8;
    /// Sequence is stored reverse-complemented (0x10).
    pub const REVERSE: u16 = 0x10;
    /// Sequence of the next segment is stored reverse-complemented (0x20).
    pub const MATE_REVERSE: u16 = 0x20;
    /// First segment of the template (0x40).
    pub const FIRST: u16 = 0x40;
    /// Last segment of the template (0x80).
    pub const LAST: u16 = 0x80;
    /// Secondary alignment (0x100).
    pub const SECONDARY: u16 = 0x100;
    /// Failed quality checks (0x200).
    pub const QC_FAIL: u16 = 0x200;
    /// PCR or optical duplicate (0x400).
    pub const DUPLICATE: u16 = 0x400;
    /// Supplementary alignment (0x800).
    pub const SUPPLEMENTARY: u16 = 0x800;

    /// True if every bit of `mask` is set.
    #[inline]
    pub const fn has(self, mask: u16) -> bool {
        self.0 & mask == mask
    }

    /// True if any bit of `mask` is set.
    #[inline]
    pub const fn any(self, mask: u16) -> bool {
        self.0 & mask != 0
    }

    /// Segment is unmapped.
    #[inline]
    pub const fn is_unmapped(self) -> bool {
        self.has(Self::UNMAPPED)
    }

    /// Sequence is stored reverse-complemented.
    #[inline]
    pub const fn is_reverse(self) -> bool {
        self.has(Self::REVERSE)
    }

    /// Template has several segments.
    #[inline]
    pub const fn is_paired(self) -> bool {
        self.has(Self::PAIRED)
    }
}

/// Strand the read aligns to.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Strand {
    /// The read is stored as sequenced.
    Forward,
    /// The read is stored reverse-complemented.
    Reverse,
}

impl Strand {
    /// The other strand.
    pub const fn opposite(self) -> Self {
        match self {
            Self::Forward => Self::Reverse,
            Self::Reverse => Self::Forward,
        }
    }
}

/// Kind of a CIGAR operation.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum CigarKind {
    /// `M`: alignment match or mismatch.
    Match,
    /// `I`: insertion to the reference.
    Insertion,
    /// `D`: deletion from the reference.
    Deletion,
    /// `N`: skipped region of the reference.
    Skip,
    /// `S`: soft clip; the bases are in the record.
    SoftClip,
    /// `H`: hard clip; the bases are not in the record.
    HardClip,
    /// `P`: padding.
    Pad,
    /// `=`: sequence match.
    SequenceMatch,
    /// `X`: sequence mismatch.
    SequenceMismatch,
}

impl CigarKind {
    /// The kind for a SAM CIGAR character.
    pub const fn from_char(c: u8) -> Option<Self> {
        Some(match c {
            b'M' => Self::Match,
            b'I' => Self::Insertion,
            b'D' => Self::Deletion,
            b'N' => Self::Skip,
            b'S' => Self::SoftClip,
            b'H' => Self::HardClip,
            b'P' => Self::Pad,
            b'=' => Self::SequenceMatch,
            b'X' => Self::SequenceMismatch,
            _ => return None,
        })
    }

    /// The SAM CIGAR character.
    pub const fn to_char(self) -> u8 {
        match self {
            Self::Match => b'M',
            Self::Insertion => b'I',
            Self::Deletion => b'D',
            Self::Skip => b'N',
            Self::SoftClip => b'S',
            Self::HardClip => b'H',
            Self::Pad => b'P',
            Self::SequenceMatch => b'=',
            Self::SequenceMismatch => b'X',
        }
    }

    /// True for `M`, `=` and `X`: one read base against one reference base.
    #[inline]
    pub const fn is_aligned(self) -> bool {
        matches!(
            self,
            Self::Match | Self::SequenceMatch | Self::SequenceMismatch
        )
    }

    /// True if the operation uses up bases of the stored sequence.
    #[inline]
    pub const fn consumes_read(self) -> bool {
        self.is_aligned() || matches!(self, Self::Insertion | Self::SoftClip)
    }

    /// True if the operation uses up reference positions.
    #[inline]
    pub const fn consumes_reference(self) -> bool {
        self.is_aligned() || matches!(self, Self::Deletion | Self::Skip)
    }
}

/// One CIGAR operation.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct CigarOp {
    /// What the operation does.
    pub kind: CigarKind,
    /// How many bases or positions it covers.
    pub len: u32,
}

impl CigarOp {
    /// Creates an operation.
    pub const fn new(kind: CigarKind, len: u32) -> Self {
        Self { kind, len }
    }
}

/// The text is not a CIGAR string.
#[derive(Clone, Debug, PartialEq, Eq, thiserror::Error)]
#[error("invalid CIGAR string `{0}`")]
pub struct InvalidCigar(pub String);

/// Parses a SAM CIGAR string. `*` gives an empty list.
pub fn parse_cigar(text: &[u8]) -> Result<Vec<CigarOp>, InvalidCigar> {
    let invalid = || InvalidCigar(String::from_utf8_lossy(text).into_owned());
    if text == b"*" {
        return Ok(Vec::new());
    }
    let mut ops = Vec::new();
    let mut len: Option<u32> = None;
    for &c in text {
        if c.is_ascii_digit() {
            let digit = u32::from(c - b'0');
            len = Some(
                len.unwrap_or(0)
                    .checked_mul(10)
                    .and_then(|n| n.checked_add(digit))
                    .ok_or_else(invalid)?,
            );
        } else {
            let kind = CigarKind::from_char(c).ok_or_else(invalid)?;
            ops.push(CigarOp::new(kind, len.take().ok_or_else(invalid)?));
        }
    }
    if len.is_some() || ops.is_empty() {
        return Err(invalid());
    }
    Ok(ops)
}

/// One alignment record.
///
/// Positions are 0-based. Bases are ASCII as decoded from the file; qualities
/// are raw Phred values, and empty when the file has none.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Record {
    /// Read name.
    pub name: Vec<u8>,
    /// SAM flags.
    pub flags: Flags,
    /// Index of the reference sequence in the header, if the read is placed.
    pub reference_id: Option<u32>,
    /// Leftmost reference position of the alignment, 0-based.
    pub position: Option<u64>,
    /// Mapping quality; `None` when the file gives 255 or nothing.
    pub mapping_quality: Option<u8>,
    /// CIGAR operations; empty when the file has `*`.
    pub cigar: Vec<CigarOp>,
    /// Read bases as stored, that is in reference orientation.
    pub sequence: Vec<u8>,
    /// Base qualities as Phred values, parallel to `sequence`, or empty.
    pub qualities: Vec<u8>,
    /// Index of the mate's reference sequence.
    pub mate_reference_id: Option<u32>,
    /// Leftmost reference position of the mate, 0-based.
    pub mate_position: Option<u64>,
    /// Signed observed template length.
    pub template_length: i64,
    /// The `MD` tag, without the `MD:Z:` prefix.
    pub md: Option<Vec<u8>>,
    /// The `NM` tag.
    pub edit_distance: Option<u32>,
    /// The `RG` tag.
    pub read_group: Option<Vec<u8>>,
}

impl Record {
    /// Empties the record and keeps its buffers, so a reader can fill it again
    /// without allocating.
    pub fn clear(&mut self) {
        self.name.clear();
        self.flags = Flags::default();
        self.reference_id = None;
        self.position = None;
        self.mapping_quality = None;
        self.cigar.clear();
        self.sequence.clear();
        self.qualities.clear();
        self.mate_reference_id = None;
        self.mate_position = None;
        self.template_length = 0;
        self.md = None;
        self.edit_distance = None;
        self.read_group = None;
    }

    /// Strand the read aligns to.
    #[inline]
    pub fn strand(&self) -> Strand {
        if self.flags.is_reverse() {
            Strand::Reverse
        } else {
            Strand::Forward
        }
    }

    /// Number of reference positions the alignment covers, skips included.
    pub fn reference_span(&self) -> u64 {
        self.cigar
            .iter()
            .filter(|op| op.kind.consumes_reference())
            .map(|op| u64::from(op.len))
            .sum()
    }
}

impl fmt::Display for Record {
    /// The read name, for messages.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&String::from_utf8_lossy(&self.name))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cigar_round_trip() {
        let ops = parse_cigar(b"3H5S10M2I4D7N1P8=9X").unwrap();
        let text: String = ops
            .iter()
            .map(|op| format!("{}{}", op.len, op.kind.to_char() as char))
            .collect();
        assert_eq!(text, "3H5S10M2I4D7N1P8=9X");
        assert_eq!(parse_cigar(b"*").unwrap(), []);
    }

    #[test]
    fn cigar_rejects_malformed_text() {
        for text in ["", "M", "10", "10M5", "10Q", "5M-3I", "99999999999M"] {
            assert!(parse_cigar(text.as_bytes()).is_err(), "{text}");
        }
    }

    #[test]
    fn what_each_operation_consumes() {
        use CigarKind::*;
        let read: Vec<_> = [Match, Insertion, SoftClip, SequenceMatch, SequenceMismatch].into();
        let reference: Vec<_> = [Match, Deletion, Skip, SequenceMatch, SequenceMismatch].into();
        for kind in [
            Match,
            Insertion,
            Deletion,
            Skip,
            SoftClip,
            HardClip,
            Pad,
            SequenceMatch,
            SequenceMismatch,
        ] {
            assert_eq!(kind.consumes_read(), read.contains(&kind), "{kind:?}");
            assert_eq!(
                kind.consumes_reference(),
                reference.contains(&kind),
                "{kind:?}"
            );
        }
    }

    #[test]
    fn reference_span_counts_deletions_and_skips() {
        let record = Record {
            cigar: parse_cigar(b"5S10M2I3D100N10M4H").unwrap(),
            ..Record::default()
        };
        assert_eq!(record.reference_span(), 123);
    }

    #[test]
    fn clear_resets_every_field() {
        let mut record = Record {
            name: b"r".to_vec(),
            flags: Flags(Flags::REVERSE),
            reference_id: Some(1),
            position: Some(2),
            mapping_quality: Some(3),
            cigar: parse_cigar(b"1M").unwrap(),
            sequence: b"A".to_vec(),
            qualities: vec![30],
            mate_reference_id: Some(4),
            mate_position: Some(5),
            template_length: 6,
            md: Some(b"1".to_vec()),
            edit_distance: Some(0),
            read_group: Some(b"rg".to_vec()),
        };
        record.clear();
        assert_eq!(record, Record::default());
    }
}
