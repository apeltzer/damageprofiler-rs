//! `MD` tags: the reference bases under an alignment.
//!
//! DamageProfiler 1.1 never looks at the reference directly. It asks htsjdk
//! 2.22.0 for a pseudo-reference built from the read, the CIGAR and the `MD`
//! tag (`SequenceUtil.makeReferenceFromAlignment`), and when a read has no
//! `MD` tag it first lets htsjdk compute one from the FASTA
//! (`SequenceUtil.calculateMdAndNmTags`). The two functions of this module do
//! the same, so that the `dp-1.1` numbers agree base for base:
//!
//! * [`reference_from_md`] accepts and rejects the same tags as htsjdk and
//!   yields the same bases: the read base where the tag says match, the tag's
//!   own character where it says mismatch.
//! * [`htsjdk_md`] writes the tag htsjdk would compute from a reference
//!   sequence, with its comparison rule and its treatment of the sequence end.
//!
//! What htsjdk does was read from its source and is checked against output of
//! the Java tool in `tests/dp11_view_against_java.rs`.

use crate::record::{CigarKind, CigarOp, Record};

/// Whether an accepted `MD` tag describes exactly the aligned reference.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MdFit {
    /// The tag ends where the alignment ends.
    Exact,
    /// The tag goes on after the alignment is complete. htsjdk does not look at
    /// the rest, so neither does the `dp-1.1` mode; a tag like this usually means
    /// the read was trimmed after the tag was written.
    Longer,
}

/// Why an `MD` tag cannot be used with its record.
#[derive(Clone, Copy, Debug, PartialEq, Eq, thiserror::Error)]
pub enum MdError {
    /// The read has another number of bases than its CIGAR describes.
    #[error("the CIGAR describes {cigar} read bases but the read has {sequence}")]
    SequenceLength {
        /// Read bases according to the CIGAR.
        cigar: u64,
        /// Bases in the stored sequence.
        sequence: usize,
    },
    /// The tag ends before every aligned base is described.
    #[error("the MD tag ends before the alignment does")]
    TooShort,
    /// A character that is not a digit, `^`, or one of `ACGTN` in either case.
    #[error("the MD tag has an unexpected character at byte {0}")]
    Syntax(usize),
    /// A number that does not fit htsjdk's 32-bit integer.
    #[error("the MD tag has a number that is too large at byte {0}")]
    Number(usize),
    /// A deletion in the tag where the CIGAR has none, or one of another length.
    #[error("the MD tag has a deletion that the CIGAR does not have at byte {0}")]
    UnexpectedDeletion(usize),
    /// Matches or a mismatch in the tag where the CIGAR has a deletion.
    #[error("the CIGAR has a deletion that the MD tag does not have")]
    MissingDeletion,
}

enum Token<'a> {
    Matches(u32),
    Mismatch(u8),
    Deletion(&'a [u8]),
    End,
}

/// htsjdk's pattern: `\G(?:([0-9]+)|([ACTGNactgn])|(\^[ACTGNactgn]+))`.
struct Tokens<'a> {
    md: &'a [u8],
    at: usize,
}

const fn is_md_base(byte: u8) -> bool {
    matches!(byte.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'N')
}

impl<'a> Tokens<'a> {
    fn run(&self, from: usize, accept: impl Fn(u8) -> bool) -> usize {
        self.md[from..]
            .iter()
            .position(|&b| !accept(b))
            .map_or(self.md.len(), |n| from + n)
    }

    fn next(&mut self) -> Result<Token<'a>, MdError> {
        let start = self.at;
        let Some(&first) = self.md.get(start) else {
            return Ok(Token::End);
        };
        if first.is_ascii_digit() {
            self.at = self.run(start, |b| b.is_ascii_digit());
            // Java's Integer.parseInt: at most 2^31 - 1.
            let number = self.md[start..self.at].iter().try_fold(0u32, |n, &digit| {
                n.checked_mul(10)?
                    .checked_add(u32::from(digit - b'0'))
                    .filter(|&n| n <= i32::MAX as u32)
            });
            number.map(Token::Matches).ok_or(MdError::Number(start))
        } else if is_md_base(first) {
            self.at = start + 1;
            Ok(Token::Mismatch(first))
        } else if first == b'^' {
            self.at = self.run(start + 1, is_md_base);
            if self.at == start + 1 {
                return Err(MdError::Syntax(start));
            }
            Ok(Token::Deletion(&self.md[start + 1..self.at]))
        } else {
            Err(MdError::Syntax(start))
        }
    }
}

/// Rebuilds the reference bases under an alignment from its `MD` tag.
///
/// Appends to `out` one byte for every `M`, `=`, `X` and `D` position of the
/// CIGAR, in reference order, which is the layout of
/// [`AlignedReference::bases`](crate::view::AlignedReference). Where the tag
/// says match the byte is the read's own, unchanged; at a mismatch and in a
/// deletion it is the tag's character, unchanged, so lowercase stays lowercase.
///
/// The tag is accepted exactly when DamageProfiler 1.1 can use it:
///
/// * A run of matches may continue across an insertion, a soft clip or a
///   skipped region.
/// * A deletion must be written as one `^` group of exactly the CIGAR's length.
/// * Only `A`, `C`, `G`, `T`, `N` in either case may appear as bases.
/// * Whatever follows once the alignment is complete is ignored; the result is
///   then [`MdFit::Longer`].
///
/// `out` is cleared first. On an error its content is unspecified.
pub fn reference_from_md(
    cigar: &[CigarOp],
    sequence: &[u8],
    md: &[u8],
    out: &mut Vec<u8>,
) -> Result<MdFit, MdError> {
    out.clear();
    let read_bases: u64 = cigar
        .iter()
        .filter(|op| op.kind.consumes_read())
        .map(|op| u64::from(op.len))
        .sum();
    if read_bases != sequence.len() as u64 {
        return Err(MdError::SequenceLength {
            cigar: read_bases,
            sequence: sequence.len(),
        });
    }

    let mut tokens = Tokens { md, at: 0 };
    let mut read = 0usize;
    // Matches announced by the tag and not used yet.
    let mut matches = 0usize;

    for op in cigar {
        let len = op.len as usize;
        match op.kind {
            CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                let mut left = len;
                while left > 0 {
                    if matches > 0 {
                        let n = matches.min(left);
                        out.extend_from_slice(&sequence[read..read + n]);
                        read += n;
                        matches -= n;
                        left -= n;
                        continue;
                    }
                    let at = tokens.at;
                    match tokens.next()? {
                        Token::Matches(n) => matches = n as usize,
                        Token::Mismatch(base) => {
                            out.push(base);
                            read += 1;
                            left -= 1;
                        }
                        Token::Deletion(_) => return Err(MdError::UnexpectedDeletion(at)),
                        Token::End => return Err(MdError::TooShort),
                    }
                }
            }
            CigarKind::Deletion => {
                // htsjdk would fill the deletion with read bases here and run out of
                // read later, so this never yields a usable reference.
                if matches > 0 {
                    return Err(MdError::MissingDeletion);
                }
                loop {
                    let at = tokens.at;
                    match tokens.next()? {
                        Token::Matches(0) => {}
                        Token::Matches(_) | Token::Mismatch(_) => {
                            return Err(MdError::MissingDeletion);
                        }
                        Token::Deletion(bases) if bases.len() == len => {
                            out.extend_from_slice(bases);
                            break;
                        }
                        Token::Deletion(_) => return Err(MdError::UnexpectedDeletion(at)),
                        Token::End => return Err(MdError::TooShort),
                    }
                }
            }
            CigarKind::Insertion | CigarKind::SoftClip => read += len,
            CigarKind::Skip | CigarKind::HardClip | CigarKind::Pad => {}
        }
    }
    // A tag normally ends with a run, which is "0" after a final mismatch or deletion
    // and is not needed to complete the alignment.
    let rest_is_zero = md[tokens.at..].iter().all(|&b| b == b'0');
    Ok(if matches == 0 && rest_is_zero {
        MdFit::Exact
    } else {
        MdFit::Longer
    })
}

/// htsjdk's table of IUPAC codes as bit sets, in either case; `.` counts as `N`.
const fn iupac_mask(base: u8) -> u8 {
    const A: u8 = 1;
    const C: u8 = 2;
    const G: u8 = 4;
    const T: u8 = 8;
    match base.to_ascii_uppercase() {
        b'A' => A,
        b'C' => C,
        b'G' => G,
        b'T' => T,
        b'M' => A | C,
        b'R' => A | G,
        b'W' => A | T,
        b'S' => C | G,
        b'Y' => C | T,
        b'K' => G | T,
        b'V' => A | C | G,
        b'H' => A | C | T,
        b'D' => A | G | T,
        b'B' => C | G | T,
        b'N' | b'.' => A | C | G | T,
        _ => 0,
    }
}

fn push_number(md: &mut Vec<u8>, number: u64) {
    md.extend_from_slice(number.to_string().as_bytes());
}

/// Writes the `MD` tag htsjdk 2.22.0 computes for an alignment without one.
///
/// `contig` is the whole reference sequence as stored in the FASTA and
/// `position` the 0-based start of the alignment on it. `md` is cleared first.
///
/// The rules are those of `SequenceUtil.calculateMdAndNmTags`, which differ
/// from samtools in ways that reach the counts:
///
/// * Two bases match when they are the same IUPAC code, ignoring case. So `N`
///   matches `N`, and `A` does not match `R`.
/// * At a mismatch and in a deletion the reference character is written as it
///   is. A lowercase or ambiguous character therefore ends up in the tag;
///   [`reference_from_md`] then keeps the lowercase one and rejects a tag with an
///   ambiguity code, which is how DamageProfiler 1.1 comes to skip such reads.
/// * Where the alignment runs past the end of the sequence the tag stops, and
///   [`reference_from_md`] rejects it as too short.
///
/// The read must have the number of bases its CIGAR describes; bases the read
/// does not have are treated as past the end.
pub fn htsjdk_md(
    cigar: &[CigarOp],
    sequence: &[u8],
    position: u64,
    contig: &[u8],
    md: &mut Vec<u8>,
) {
    md.clear();
    let mut reference = usize::try_from(position).unwrap_or(usize::MAX);
    let mut read = 0usize;
    let mut matches = 0u64;

    'cigar: for op in cigar {
        let len = op.len as usize;
        match op.kind {
            CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                for offset in 0..len {
                    let pair = reference
                        .checked_add(offset)
                        .and_then(|at| contig.get(at))
                        .zip(sequence.get(read + offset));
                    let Some((&reference_base, &read_base)) = pair else {
                        break 'cigar;
                    };
                    if iupac_mask(read_base) == iupac_mask(reference_base) || read_base == 0 {
                        matches += 1;
                    } else {
                        push_number(md, matches);
                        md.push(reference_base);
                        matches = 0;
                    }
                }
                reference = reference.saturating_add(len);
                read += len;
            }
            CigarKind::Deletion => {
                push_number(md, matches);
                md.push(b'^');
                matches = 0;
                for offset in 0..len {
                    let base = reference.checked_add(offset).and_then(|at| contig.get(at));
                    match base {
                        Some(&base) if base != 0 => md.push(base),
                        _ => break 'cigar,
                    }
                }
                reference = reference.saturating_add(len);
            }
            CigarKind::Insertion | CigarKind::SoftClip => read += len,
            CigarKind::Skip => reference = reference.saturating_add(len),
            CigarKind::HardClip | CigarKind::Pad => {}
        }
    }
    push_number(md, matches);
}

/// The `MD` tag and the number of differences (`NM`) of a record, as samtools
/// makes them up for the reads of a CRAM file that are stored without them.
///
/// Two bases match when they are the same letter, ignoring case, but `N`
/// matches nothing, not even `N`. The bases of the reference are written in
/// uppercase. What lies past the end of the sequence is neither in the tag nor
/// counted.
pub fn differences(record: &Record, position: u64, contig: &[u8]) -> (Vec<u8>, u32) {
    let base = |at: usize| contig.get(at).map(u8::to_ascii_uppercase);
    let mut md = Vec::new();
    let mut reference = usize::try_from(position).unwrap_or(usize::MAX);
    let mut read = 0usize;
    let mut matches = 0u64;
    let mut distance = 0;
    for op in &record.cigar {
        let len = op.len as usize;
        match op.kind {
            CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                let bases = record.sequence.iter().skip(read).take(len);
                for (offset, read_base) in bases.enumerate() {
                    let Some(there) = base(reference.saturating_add(offset)) else {
                        break;
                    };
                    if there != b'N' && read_base.eq_ignore_ascii_case(&there) {
                        matches += 1;
                    } else {
                        push_number(&mut md, matches);
                        md.push(there);
                        matches = 0;
                        distance += 1;
                    }
                }
            }
            CigarKind::Deletion => {
                push_number(&mut md, matches);
                md.push(b'^');
                md.extend((0..len).map_while(|offset| base(reference.saturating_add(offset))));
                matches = 0;
                distance += op.len;
            }
            CigarKind::Insertion => distance += op.len,
            CigarKind::Skip | CigarKind::SoftClip | CigarKind::HardClip | CigarKind::Pad => {}
        }
        if op.kind.consumes_read() {
            read += len;
        }
        if op.kind.consumes_reference() {
            reference = reference.saturating_add(len);
        }
    }
    push_number(&mut md, matches);
    (md, distance)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::record::parse_cigar;

    fn from_md(cigar: &str, sequence: &str, md: &str) -> Result<(String, MdFit), MdError> {
        let cigar = parse_cigar(cigar.as_bytes()).unwrap();
        let mut out = Vec::new();
        let fit = reference_from_md(&cigar, sequence.as_bytes(), md.as_bytes(), &mut out)?;
        Ok((String::from_utf8(out).unwrap(), fit))
    }

    fn exact(cigar: &str, sequence: &str, md: &str) -> String {
        let (reference, fit) = from_md(cigar, sequence, md).unwrap();
        assert_eq!(fit, MdFit::Exact);
        reference
    }

    fn to_md(cigar: &str, sequence: &str, position: u64, contig: &str) -> String {
        let cigar = parse_cigar(cigar.as_bytes()).unwrap();
        let mut md = Vec::new();
        htsjdk_md(
            &cigar,
            sequence.as_bytes(),
            position,
            contig.as_bytes(),
            &mut md,
        );
        String::from_utf8(md).unwrap()
    }

    #[test]
    fn matches_take_the_read_base_and_mismatches_the_tag_base() {
        assert_eq!(exact("6M", "ACGTAC", "6"), "ACGTAC");
        assert_eq!(exact("6M", "ACGTAC", "2T3"), "ACTTAC");
        assert_eq!(exact("6M", "ACGTAC", "0C0A4"), "CAGTAC");
        assert_eq!(exact("6M", "ACGTAC", "5G0"), "ACGTAG");
        assert_eq!(exact("6M", "ACGTAC", "5G"), "ACGTAG");
    }

    #[test]
    fn characters_are_passed_through_unchanged() {
        assert_eq!(exact("4M", "acNt", "4"), "acNt");
        assert_eq!(exact("4M", "ACGT", "1n1a"), "AnGa");
        assert_eq!(exact("2M2D2M", "ACGT", "2^ac2"), "ACacGT");
    }

    #[test]
    fn deleted_bases_are_part_of_the_reference() {
        assert_eq!(exact("2M2D2M", "ACGT", "2^TT2"), "ACTTGT");
        assert_eq!(exact("2M1D2M", "ACGT", "2^T0A1"), "ACTAT");
        // A zero-length run before the deletion is what samtools writes after a mismatch.
        assert_eq!(exact("2M1D2M", "ACGT", "1G0^T2"), "AGTGT");
    }

    #[test]
    fn a_run_of_matches_continues_across_insertions_clips_and_skips() {
        assert_eq!(exact("2M2I2M", "ACGGTT", "4"), "ACTT");
        assert_eq!(exact("2S2M3N2M1S", "TTACGTA", "4"), "ACGT");
        assert_eq!(exact("3H2M2P2M3H", "ACGT", "1T2"), "ATGT");
        assert_eq!(exact("2=1X1=", "ACGT", "2A1"), "ACAT");
    }

    #[test]
    fn only_insertions_and_clips_need_an_empty_tag() {
        assert_eq!(exact("2S2I", "ACGT", ""), "");
        assert_eq!(exact("2S2I", "ACGT", "0"), "");
    }

    #[test]
    fn a_tag_that_goes_on_is_accepted_and_flagged() {
        assert_eq!(
            from_md("4M", "ACGT", "10"),
            Ok(("ACGT".into(), MdFit::Longer))
        );
        assert_eq!(
            from_md("4M", "ACGT", "4A5"),
            Ok(("ACGT".into(), MdFit::Longer))
        );
        assert_eq!(
            from_md("4M", "ACGT", "4^AC"),
            Ok(("ACGT".into(), MdFit::Longer))
        );
        // htsjdk does not look at the rest at all.
        assert_eq!(
            from_md("4M", "ACGT", "4?!"),
            Ok(("ACGT".into(), MdFit::Longer))
        );
    }

    #[test]
    fn a_short_tag_is_rejected() {
        assert_eq!(from_md("6M", "ACGTAC", "4"), Err(MdError::TooShort));
        assert_eq!(from_md("6M", "ACGTAC", ""), Err(MdError::TooShort));
        assert_eq!(from_md("2M2D2M", "ACGT", "2"), Err(MdError::TooShort));
    }

    #[test]
    fn characters_outside_the_pattern_are_rejected() {
        assert_eq!(from_md("6M", "ACGTAC", "2R3"), Err(MdError::Syntax(1)));
        assert_eq!(
            from_md("2M2D2M", "ACGT", "2^AR2"),
            Err(MdError::UnexpectedDeletion(1))
        );
        assert_eq!(from_md("2M2D2M", "ACGT", "2^2"), Err(MdError::Syntax(1)));
        assert_eq!(from_md("6M", "ACGTAC", "2 3"), Err(MdError::Syntax(1)));
        assert_eq!(
            from_md("6M", "ACGTAC", "2147483648"),
            Err(MdError::Number(0))
        );
        assert!(from_md("6M", "ACGTAC", "2147483647").is_ok());
    }

    #[test]
    fn deletions_must_agree_with_the_cigar() {
        assert_eq!(
            from_md("6M", "ACGTAC", "2^AC2"),
            Err(MdError::UnexpectedDeletion(1))
        );
        assert_eq!(
            from_md("2M1D2M", "ACGT", "2^AC2"),
            Err(MdError::UnexpectedDeletion(1))
        );
        assert_eq!(
            from_md("2M2D2M", "ACGT", "2^A^C2"),
            Err(MdError::UnexpectedDeletion(1))
        );
        assert_eq!(
            from_md("2M2D2M", "ACGT", "6"),
            Err(MdError::MissingDeletion)
        );
        assert_eq!(
            from_md("2M2D2M", "ACGT", "2A^C2"),
            Err(MdError::MissingDeletion)
        );
        assert_eq!(
            from_md("2M2D2M", "ACGT", "2AC2"),
            Err(MdError::MissingDeletion)
        );
    }

    #[test]
    fn the_read_must_have_the_bases_of_its_cigar() {
        assert_eq!(
            from_md("6M", "ACGT", "6"),
            Err(MdError::SequenceLength {
                cigar: 6,
                sequence: 4
            })
        );
        assert_eq!(
            from_md("4M", "", "4"),
            Err(MdError::SequenceLength {
                cigar: 4,
                sequence: 0
            })
        );
    }

    #[test]
    fn computed_tag_compares_iupac_codes_ignoring_case() {
        //                       0123456789
        let contig = "ACGTacgtNRAC";
        assert_eq!(to_md("4M", "ACGT", 0, contig), "4");
        assert_eq!(to_md("4M", "ACGT", 4, contig), "4");
        assert_eq!(to_md("4M", "AGGT", 4, contig), "1c2");
        assert_eq!(to_md("2M", "NR", 8, contig), "2");
        assert_eq!(to_md("2M", "AA", 8, contig), "0N0R0");
        assert_eq!(to_md("2M", ".G", 8, contig), "1R0");
    }

    #[test]
    fn computed_tag_follows_the_cigar() {
        let contig = "ACGTACGTAC";
        assert_eq!(to_md("2M2D2M", "ACAC", 0, contig), "2^GT2");
        assert_eq!(to_md("2M2I2M", "ACTTGT", 0, contig), "4");
        assert_eq!(to_md("2S2M4N2M3H", "TTACGT", 0, contig), "4");
        assert_eq!(to_md("1M1D1M", "AT", 0, contig), "1^C0G0");
    }

    #[test]
    fn computed_tag_stops_at_the_end_of_the_sequence() {
        let contig = "ACGTACGTAC";
        assert_eq!(to_md("4M", "ACAC", 8, contig), "2");
        assert_eq!(to_md("4M", "ACAC", 20, contig), "0");
        assert_eq!(to_md("1M3D", "A", 8, contig), "1^C0");
        // The short tag is then refused, which is how such a read gets skipped.
        assert_eq!(from_md("4M", "ACAC", "2"), Err(MdError::TooShort));
    }

    #[test]
    fn computed_tag_and_parser_together_give_the_java_pseudo_reference() {
        //            0123456789012
        let contig = "ACGTacgtNNACGT";
        let cigar = "2S4M2D3M1I3M";
        let read = "TTACGAGTNTACG";
        let md = to_md(cigar, read, 0, contig);
        assert_eq!(md, "3T0^ac3N0A0C0");
        // Matching positions carry the read's characters, the others the reference's.
        assert_eq!(exact(cigar, read, &md), "ACGTacGTNNAC");
    }
}
