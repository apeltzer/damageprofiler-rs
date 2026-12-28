//! The PMD score of a read: how much more likely its bases are if it carries
//! post-mortem damage than if it does not (Skoglund et al. 2014).
//!
//! Under an ancient molecule, a base at distance `k` from the end where the
//! damage shows is damaged with probability `D(k) = 0.3 * 0.7^k + 0.01`, under
//! a modern one with 0.001 everywhere. With the sequencing error `e` of its
//! base quality, a third of the error probability, and a polymorphism of
//! 0.001, a base matches the reference with
//!
//! ```text
//! (1 - D)(1 - e)(1 - p) + D e (1 - p) + (1 - D) e p
//! ```
//!
//! and shows the damage otherwise. The score is the sum, over the bases that
//! can show damage, of the logarithm of the ratio between the two models. A
//! read with other bases than the reference's and the damaged one there tells
//! nothing.
//!
//! * **Double-stranded library:** reference `C` read as `C` or `T`, by the
//!   distance from the 5' end, and reference `G` read as `G` or `A`, by the
//!   distance from the 3' end.
//! * **Single-stranded library:** reference `C` read as `C` or `T` only, and
//!   the damage of either end can have changed it. A base is intact if
//!   neither did.
//!
//! The treatment says which bases can show damage
//! ([`Library::every_context`]). PMDtools 0.60 scores double-stranded
//! libraries by the same formula. [`Pmdtools`] is its way of finding the
//! bases, slips included; `docs/deviations.md` lists them.

use crate::library::{Library, Strandedness, Treatment};
use crate::record::{CigarKind, Record};
use crate::view::{
    AlignedReference, AlignmentView, Column, ColumnKind, Context, EventSink, NativeView,
    ReadSummary, WalkError,
};

/// The release of PMDtools whose scores [`Pmdtools`] gives.
pub const VERSION: &str = "0.60";

/// The chance of damage next to an end, above that everywhere.
const TERMINAL: f64 = 0.3;
/// The chance of damage everywhere in an ancient molecule.
const EVERYWHERE: f64 = 0.01;
/// The chance of damage everywhere in a modern molecule.
const MODERN: f64 = 0.001;
/// The chance that the individual differs from the reference.
const POLYMORPHISM: f64 = 0.001;

/// Distances that are told apart. From here on the chance of damage is
/// [`EVERYWHERE`] to the last digit of a float.
const DISTANCES: usize = 128;
/// Base qualities that are told apart, those that SAM has letters for.
const QUALITIES: usize = 94;

/// The score of a read.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Score {
    /// The natural logarithm of the ratio of the likelihoods; 0 if no base
    /// tells anything.
    pub value: f64,
    /// The number of bases that tell something.
    pub sites: u32,
}

/// Computes scores for one kind of library.
#[derive(Clone, Debug)]
pub struct Scorer {
    library: Library,
    min_base_quality: u8,
    damage: Vec<f64>,
    errors: Vec<f64>,
    /// What one base adds in a double-stranded library, by distance, quality
    /// and whether it is damaged.
    adds: Vec<[f64; 2]>,
}

/// The chance that a base matches the reference, for these chances of
/// damage from either end and of an error. `other` is 0 where only one end
/// matters.
fn matches(damage: f64, other: f64, error: f64) -> f64 {
    let (same, intact) = (1.0 - POLYMORPHISM, 1.0 - other);
    (1.0 - damage) * (1.0 - error) * same * intact
        + damage * error * same * intact
        + other * error * same * (1.0 - damage)
        + error * POLYMORPHISM * intact * (1.0 - damage)
}

/// What a base adds to the score.
fn adds(damage: f64, other: Option<f64>, error: f64, damaged: bool) -> f64 {
    let ancient = matches(damage, other.unwrap_or(0.0), error);
    let modern = matches(MODERN, other.map_or(0.0, |_| MODERN), error);
    if damaged {
        libm::log((1.0 - ancient) / (1.0 - modern))
    } else {
        libm::log(ancient / modern)
    }
}

impl Scorer {
    /// Scores for this kind of library. Bases of a quality below
    /// `min_base_quality` tell nothing.
    pub fn new(library: Library, min_base_quality: u8) -> Self {
        let damage: Vec<f64> = (0..DISTANCES)
            .map(|k| libm::pow(1.0 - TERMINAL, k as f64) * TERMINAL + EVERYWHERE)
            .collect();
        let errors: Vec<f64> = (0..QUALITIES)
            .map(|q| libm::pow(10.0, -(q as f64) / 10.0) / 3.0)
            .collect();
        let adds = damage
            .iter()
            .flat_map(|&damage| {
                errors
                    .iter()
                    .map(move |&error| [false, true].map(|show| adds(damage, None, error, show)))
            })
            .collect();
        Self {
            library,
            min_base_quality,
            damage,
            errors,
            adds,
        }
    }

    /// The kind of library.
    pub const fn library(&self) -> Library {
        self.library
    }

    /// What a base adds whose damage comes from one end.
    fn one_ended(&self, distance: usize, quality: u8, damaged: bool) -> f64 {
        let (distance, quality) = (distance.min(DISTANCES - 1), quality_index(quality));
        self.adds[distance * QUALITIES + quality][usize::from(damaged)]
    }

    /// What a base adds whose damage comes from either end.
    fn two_ended(&self, five: usize, three: usize, quality: u8, damaged: bool) -> f64 {
        let damage = |distance: usize| self.damage[distance.min(DISTANCES - 1)];
        let error = self.errors[quality_index(quality)];
        adds(damage(five), Some(damage(three)), error, damaged)
    }

    /// The score of a read whose reference bases are `reference`. `None` if
    /// it has no base qualities.
    pub fn score(
        &self,
        record: &Record,
        reference: &AlignedReference<'_>,
    ) -> Result<Option<Score>, WalkError> {
        let mut sum = Sum {
            scorer: self,
            score: Score::default(),
        };
        NativeView.walk(record, reference, &mut sum)?;
        Ok((!record.qualities.is_empty()).then_some(sum.score))
    }
}

/// Where a quality is in the tables. SAM has none above 93.
fn quality_index(quality: u8) -> usize {
    usize::from(quality).min(QUALITIES - 1)
}

/// Adds up the bases of a read.
struct Sum<'a> {
    scorer: &'a Scorer,
    score: Score,
}

impl EventSink for Sum<'_> {
    fn column(&mut self, column: &Column) {
        let Some(quality) = column.quality else {
            return;
        };
        if column.kind != ColumnKind::Aligned || quality < self.scorer.min_base_quality {
            return;
        }
        let library = self.scorer.library;
        let single = library.strandedness == Strandedness::Single;
        let damaged = match (column.reference, column.read) {
            (b'C', b'C') => false,
            (b'C', b'T') => true,
            (b'G', b'G') if !single => false,
            (b'G', b'A') if !single => true,
            _ => return,
        };
        let (near, far) = if column.reference == b'C' {
            (column.pos5, column.pos3)
        } else {
            (column.pos3, column.pos5)
        };
        let shows = column.context == Context::CpG
            || library.every_context(near)
            || (single && library.every_context(far));
        if !shows {
            return;
        }
        let (near, far) = (near as usize, far as usize);
        self.score.value += if single {
            self.scorer.two_ended(near, far, quality, damaged)
        } else {
            self.scorer.one_ended(near, quality, damaged)
        };
        self.score.sites += 1;
    }

    fn read(&mut self, _: &ReadSummary) {}
}

/// Finds the bases of a read as PMDtools 0.60 does.
///
/// It rebuilds the reference from the `MD` tag alone, at the length of the
/// read, and its slips are kept: see D-28 to D-32 and D-45 to D-49 in
/// `docs/deviations.md`.
#[derive(Clone, Debug, Default)]
pub struct Pmdtools {
    read: Vec<u8>,
    reference: Vec<u8>,
    qualities: Vec<u8>,
    entries: Vec<u8>,
}

impl Pmdtools {
    /// The score of a read with this `MD` tag. `udg` says whether its line of
    /// SAM text names UDG somewhere, see [`names_udg`]. `None` if PMDtools
    /// leaves the read out, or ends with an error at it.
    pub fn score(
        &mut self,
        scorer: &Scorer,
        record: &Record,
        md: &[u8],
        udg: bool,
    ) -> Option<Score> {
        let unsupported =
            |kind| matches!(kind, CigarKind::HardClip | CigarKind::Pad | CigarKind::Skip);
        if record.qualities.len() < 2
            || record.qualities.len() != record.sequence.len()
            || record.cigar.iter().any(|op| unsupported(op.kind))
        {
            return None;
        }
        self.rebuild(record, md)?;
        if !self.reference.iter().any(|base| b"ACGT".contains(base)) {
            return None;
        }
        self.sum(scorer, record.sequence.len(), udg)
    }

    /// Lays out the read, the reference and the qualities in the orientation
    /// of the molecule.
    fn rebuild(&mut self, record: &Record, md: &[u8]) -> Option<()> {
        self.read.clear();
        self.read.extend_from_slice(&record.sequence);
        self.reference.clear();
        self.entries.clear();
        let mut at = 0usize;
        for token in md.chunk_by(|a, b| a.is_ascii_digit() == b.is_ascii_digit()) {
            if token[0].is_ascii_digit() {
                let count: usize = std::str::from_utf8(token).ok()?.parse().ok()?;
                // No read has more; the tag is damaged.
                let end = at.checked_add(count).filter(|&end| end <= 1 << 30)?;
                self.entries.resize(self.entries.len() + count, b'.');
                let slice = self
                    .read
                    .get(at.min(self.read.len())..end.min(self.read.len()));
                self.reference.extend_from_slice(slice?);
                at = end;
            } else if token.contains(&b'^') {
                let from = token.iter().position(|&byte| byte != b'^');
                self.entries
                    .extend_from_slice(&token[from.unwrap_or(token.len())..]);
            } else if token.iter().all(u8::is_ascii_alphabetic) {
                self.read.get(at)?;
                self.entries.extend_from_slice(token);
                self.reference.extend_from_slice(token);
                at += token.len();
            }
        }
        let gapped = |kind| matches!(kind, CigarKind::Insertion | CigarKind::SoftClip);
        if record.cigar.iter().any(|op| gapped(op.kind)) {
            // Deletions take up room here, as if they were bases of the read,
            // and `=` does not take up any.
            self.reference.clear();
            let mut entries = self.entries.iter();
            let mut x = 0usize;
            for op in &record.cigar {
                if op.kind == CigarKind::SequenceMatch {
                    continue;
                }
                for _ in 0..op.len {
                    let Some(&base) = self.read.get(x) else {
                        break;
                    };
                    self.reference.push(if gapped(op.kind) {
                        b'-'
                    } else {
                        entry(base, entries.next()?)
                    });
                    x += 1;
                }
            }
            for &base in &self.read[x..] {
                self.reference.push(entry(base, entries.next()?));
            }
        }
        self.qualities.clear();
        self.qualities.extend_from_slice(&record.qualities);
        if record.flags.is_reverse() {
            reverse_complement(&mut self.read);
            reverse_complement(&mut self.reference);
            self.qualities.reverse();
        }
        Some(())
    }

    /// Adds up the bases. `length` is that of the read before letters were
    /// dropped from it.
    fn sum(&self, scorer: &Scorer, length: usize, udg: bool) -> Option<Score> {
        let (read, reference) = (&self.read, &self.reference);
        let single = scorer.library.strandedness == Strandedness::Single;
        let treatment = scorer.library.treatment;
        let mut score = Score::default();
        let mut add = |value: f64| {
            score.value += value;
            score.sites += 1;
        };
        for (i, (&base, &under)) in read.iter().zip(reference).enumerate() {
            if base == b'N' || under == b'N' {
                continue;
            }
            let z = read.len() - 1 - i;
            let quality = *self.qualities.get(i)?;
            if quality < scorer.min_base_quality {
                continue;
            }
            if under == b'C' {
                // Which positions count in any context.
                let any = match treatment {
                    Treatment::Full => Some(false),
                    Treatment::Half => Some(i == 0),
                    Treatment::None if udg => Some(i == 0 || z <= 1),
                    Treatment::None => None,
                };
                if let Some(any) = any {
                    if i + 1 >= length {
                        break;
                    }
                    if *reference.get(i + 1)? != b'G' && !any {
                        continue;
                    }
                }
                let damaged = match base {
                    b'T' => true,
                    b'C' => false,
                    _ => continue,
                };
                let mut value = scorer.one_ended(i, quality, damaged);
                if single {
                    value += scorer.two_ended(i, z, quality, damaged);
                }
                add(value);
            } else if under == b'G' && !single {
                let previous = i.checked_sub(1).unwrap_or(reference.len() - 1);
                let counts = match treatment {
                    Treatment::None => true,
                    Treatment::Half => reference[previous] == b'C' || z == 0,
                    Treatment::Full => reference[previous] == b'C',
                };
                let damaged = match base {
                    b'A' if counts => true,
                    b'G' if counts => false,
                    _ => continue,
                };
                // Counted from the other end of the qualities, which is
                // another base if letters were dropped from the read.
                let quality = *self.qualities.get(self.qualities.len() - 1 - z)?;
                add(scorer.one_ended(z, quality, damaged));
            }
        }
        Some(score)
    }
}

/// The reference base for an entry of the `MD` tag, `.` being a match.
const fn entry(base: u8, entry: &u8) -> u8 {
    if *entry == b'.' { base } else { *entry }
}

/// The reverse complement as PMDtools makes it: letters that it does not
/// know are dropped.
fn reverse_complement(bases: &mut Vec<u8>) {
    bases.reverse();
    bases.retain_mut(|base| {
        *base = match *base {
            b'A' => b'T',
            b'T' => b'A',
            b'G' => b'C',
            b'C' => b'G',
            b'a' => b't',
            b't' => b'a',
            b'g' => b'c',
            b'c' => b'g',
            b'Y' | b'R' | b'N' | b'-' => *base,
            _ => return false,
        };
        true
    });
}

/// Whether PMDtools takes a line of SAM text to be of a library treated with
/// UDG: it has `UDG` anywhere, in a tag or the name of the read, but not
/// `noUDG`.
pub fn names_udg(line: &[u8]) -> bool {
    let has = |text: &[u8]| line.windows(text.len()).any(|at| at == text);
    has(b"UDG") && !has(b"noUDG")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::record::{Flags, parse_cigar};

    const SINGLE: Library = Library {
        strandedness: Strandedness::Single,
        treatment: Treatment::None,
    };

    fn record(cigar: &str, sequence: &str, flags: u16) -> Record {
        Record {
            cigar: parse_cigar(cigar.as_bytes()).unwrap(),
            sequence: sequence.as_bytes().to_vec(),
            qualities: vec![40; sequence.len()],
            flags: Flags(flags),
            ..Record::default()
        }
    }

    fn native(library: Library, record: &Record, reference: &str) -> Score {
        Scorer::new(library, 0)
            .score(record, &AlignedReference::new(reference.as_bytes()))
            .unwrap()
            .unwrap()
    }

    /// The formula of the paper worked out by hand for a quality of 40 at the
    /// end: `D` is 0.31, the error 0.0001 / 3.
    #[test]
    fn a_damaged_and_an_intact_base_add_what_the_formula_says() {
        let error = 1e-4 / 3.0;
        let same = |d: f64| {
            (1.0 - d) * (1.0 - error) * 0.999 + d * error * 0.999 + (1.0 - d) * error * 0.001
        };
        let (ancient, modern) = (same(0.31), same(0.001));
        let damaged = native(Library::default(), &record("2M", "TA", 0), "CA");
        let expected = libm::log((1.0 - ancient) / (1.0 - modern));
        assert!((damaged.value - expected).abs() < 1e-12);
        assert_eq!(damaged.sites, 1);
        let intact = native(Library::default(), &record("2M", "CA", 0), "CA");
        assert!((intact.value - libm::log(ancient / modern)).abs() < 1e-12);
        // The 3' end, and both ends of a read on the other strand.
        for (read, reference, flags) in [("TA", "TG", 0), ("AA", "AG", 16), ("TA", "CA", 16)] {
            let other = native(Library::default(), &record("2M", read, flags), reference);
            assert_eq!(other, damaged, "{read} {reference}");
        }
    }

    #[test]
    fn a_base_of_a_single_stranded_library_is_damaged_from_either_end() {
        let first = native(SINGLE, &record("4M", "TAAA", 0), "CAAA");
        let last = native(SINGLE, &record("4M", "AAAT", 0), "AAAC");
        assert_eq!((first.sites, last.sites), (1, 1));
        assert!((first.value - last.value).abs() < 1e-12);
        // Far from the other end, that end adds next to nothing but its 0.01.
        assert!(first.value > 4.5);
        // G>A is no damage there.
        assert_eq!(native(SINGLE, &record("4M", "AAAA", 0), "AAAG").sites, 0);
    }

    #[test]
    fn bases_that_tell_nothing_add_nothing() {
        let nothing = Score::default();
        for (read, reference) in [("AAAA", "AAAA"), ("AGTN", "CCGC"), ("GGCC", "CCGG")] {
            let score = native(Library::default(), &record("4M", read, 0), reference);
            assert_eq!(score, nothing, "{read} {reference}");
        }
        let scorer = Scorer::new(Library::default(), 41);
        let record = record("2M", "TA", 0);
        let reference = AlignedReference::new(b"CA");
        assert_eq!(scorer.score(&record, &reference), Ok(Some(nothing)));
        let scorer = Scorer::new(Library::default(), 40);
        assert_ne!(scorer.score(&record, &reference), Ok(Some(nothing)));
        let bare = Record {
            qualities: Vec::new(),
            ..record
        };
        assert_eq!(scorer.score(&bare, &reference), Ok(None));
    }

    /// PMDtools multiplies likelihoods, which are 0 for a long read, and its
    /// list of distances ends at 999.
    #[test]
    fn long_reads_have_a_score() {
        let bases = "C".repeat(200_000);
        let score = native(Library::default(), &record("200000M", &bases, 0), &bases);
        assert!(score.value.is_finite() && score.value < -1000.0);
        let mut pmdtools = Pmdtools::default();
        let scorer = Scorer::new(Library::default(), 0);
        let same = pmdtools.score(&scorer, &record("200000M", &bases, 0), b"200000", false);
        assert_eq!(same, Some(score));
    }

    #[test]
    fn a_damaged_tag_gives_no_score() {
        let mut pmdtools = Pmdtools::default();
        let scorer = Scorer::new(Library::default(), 0);
        for (cigar, md) in [
            ("4M", "99999999999999999999999"),
            ("4M", "4294967295"),
            ("4M", "4A"),
            ("2S2M", "1"),
            ("4M", ""),
        ] {
            let score = pmdtools.score(&scorer, &record(cigar, "CGCG", 0), md.as_bytes(), false);
            assert_eq!(score, None, "{cigar} {md}");
        }
    }

    /// Corner cases that the recorded reads do not have. The scores are those
    /// that PMDtools 0.60 printed for these reads: untreated, `--ss`, and
    /// `--UDGhalf`.
    #[test]
    fn odd_reads_have_the_scores_of_pmdtools() {
        const UNEVEN: &str = "+5:?DIIH5";
        let mut pmdtools = Pmdtools::default();
        for (flags, cigar, sequence, qualities, md, expected) in [
            // `=` next to an insertion takes up no bases.
            (
                0,
                "2=1I4M",
                "TACGCGA",
                "IIIIIII",
                "0C5",
                [-0.621, -0.763, -0.621],
            ),
            (
                0,
                "3M1I2=4M",
                "TACGCGAACA",
                "5:?DIIII5+",
                "0C7G0",
                [5.924, 7.116, 6.093],
            ),
            // Qualities turn around with the read.
            (
                16,
                "8M",
                "CGTACGTA",
                "+5:?DIIH",
                "7G0",
                [4.371, 8.989, 4.371],
            ),
            // Some letters are kept in the reverse complement, others dropped,
            // and then the qualities are those of other bases.
            (16, "9M", "CGRYACGTA", UNEVEN, "8G0", [3.452, 7.331, 3.452]),
            (16, "9M", "CGKAACGTA", UNEVEN, "8G0", [3.417, 7.307, 3.417]),
            (16, "9M", "CGTAMCGCC", UNEVEN, "9", [-0.734, -0.739, -0.654]),
            (
                16,
                "9M",
                "CGTAACGCC",
                UNEVEN,
                "2K6",
                [-0.292, -0.385, -0.231],
            ),
        ] {
            let mut record = record(cigar, sequence, flags);
            record.qualities = qualities.bytes().map(|byte| byte - 33).collect();
            let half = Library {
                treatment: Treatment::Half,
                ..Library::default()
            };
            for (library, expected) in [Library::default(), SINGLE, half].into_iter().zip(expected)
            {
                let scorer = Scorer::new(library, 0);
                let score = pmdtools.score(&scorer, &record, md.as_bytes(), false);
                let value = score.expect("a score").value;
                assert!(
                    (value - expected).abs() < 0.000_501,
                    "{cigar} {sequence} {library:?}: {value}"
                );
            }
        }
    }

    #[test]
    fn udg_is_looked_for_in_the_whole_line() {
        assert!(names_udg(b"r\t0\tRG:Z:UDGhalf"));
        assert!(!names_udg(b"r\t0\tRG:Z:noUDG\tLB:Z:UDG"));
        assert!(!names_udg(b"UD"));
    }
}
