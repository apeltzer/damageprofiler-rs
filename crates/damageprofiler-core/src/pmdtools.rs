//! The files of PMDtools 0.60: the tables of `--deamination` and `--platypus`
//! and the line of `--first`.
//!
//! PMDtools counts along the read, in the orientation of the molecule:
//! position 0 is its first base at the 5' end and, counted from the other
//! end, its last base at the 3' end. Every base of the read has a position,
//! soft-clipped and inserted bases too, which have no reference base under
//! them; deleted reference bases have none. A position counts if neither the
//! read nor the reference shows `N` there, and, with a lowest base quality,
//! if its quality reaches it. The first [`RANGE`] positions from each end are
//! written.
//!
//! * `deamination.txt`, PMDtools' `--deamination`: at the 5' end the share of
//!   each read base over reference `C`, at the 3' end over reference `G`.
//!   Which of them count follows the treatment, as PMDtools' `--UDGminus`,
//!   `--UDGhalf` and `--CpG` (`--UDGplus`) have them: all; those in CpG
//!   context and those at position 0 of their end; those in CpG context.
//! * `platypus.txt`, PMDtools' `--platypus`: the share of every read base over
//!   every reference base, apart in CpG context and outside it. From the 5'
//!   end a `C` followed by a `G` is in CpG context, from the 3' end a `G` after
//!   a `C`; every other base is in the columns outside.
//! * `first.txt`, PMDtools' `--first`, which fails in the release 0.60: the
//!   share of `T` over reference `C` at position 0 of the 5' end, of the reads
//!   that show `C` or `T` there, and its standard error
//!   `sqrt(f * (1 - f) / n)`. After full UDG, only a `C` in CpG context.
//!
//! What differs from PMDtools 0.60 is listed in `docs/deviations.md`, D-27 to
//! D-33: the CpG context is that of the reference sequence, with its bases
//! next to the read where a reference file gave them and next to insertions
//! and deletions; each read base is paired with the reference base it is
//! aligned to, after a deletion too; every base keeps its place whatever its
//! letter; and the reads are those that `profile` counts. A base whose
//! context is not known does not count where only CpG context counts, and is
//! outside CpG context in `platypus.txt`.
//!
//! Reads with hard clips, padding or skipped regions, and reads with fewer
//! than two base qualities, are left out of these files, as PMDtools leaves
//! them out. Numbers are written as Python writes them ([`python_format`]).

use std::io::{self, BufWriter, Write};
use std::path::Path;

use crate::library::Treatment;
use crate::python_format;
use crate::record::{CigarKind, Record, Strand};
use crate::view::AlignedReference;

/// The release of PMDtools whose files are written.
pub const VERSION: &str = "0.60";

/// Positions from each end in the tables, PMDtools' default of `--range`.
pub const RANGE: usize = 30;

/// The files, in the order they are written.
pub const FILES: [&str; 3] = ["deamination.txt", "platypus.txt", "first.txt"];

/// The pairs of reference and read base in the columns of `--deamination`.
const DEAMINATION_PAIRS: [&[u8; 2]; 8] = [b"CT", b"CA", b"CG", b"CC", b"GA", b"GT", b"GC", b"GG"];

/// The pairs of reference and read base in each block of `--platypus`.
const PLATYPUS_PAIRS: [&[u8; 2]; 16] = [
    b"CT", b"CA", b"CG", b"CC", b"GA", b"GT", b"GC", b"GG", b"AA", b"AT", b"AC", b"AG", b"TA",
    b"TT", b"TC", b"TG",
];

/// The index of `A`, `C`, `G`, `T` among them; 4 for every other byte. The
/// complement of index `i` is `i ^ 3`.
const BASE: [u8; 256] = {
    let mut table = [4; 256];
    let mut i = 0;
    while i < 4 {
        table[b"ACGT"[i] as usize] = i as u8;
        i += 1;
    }
    table
};
const C: u8 = 1;
const G: u8 = 2;
const T: u8 = 3;

/// Each byte as a read or reference base: `A`, `C`, `G`, `T` as 0 to 3, in
/// lowercase too, and 4 for `N` and every other byte, which count nowhere.
const SYMBOL: [u8; 256] = {
    let mut table = BASE;
    let mut i = 0;
    while i < 4 {
        table[b"acgt"[i] as usize] = i as u8;
        i += 1;
    }
    table
};

/// A read or reference byte as [`SYMBOL`] has it.
const fn symbol(byte: u8) -> u8 {
    SYMBOL[byte as usize]
}

/// End 0 is the 5' end, end 1 the 3' end.
const ENDS: usize = 2;

/// Where the counter of a pair of `platypus.txt` is: per end, then outside
/// CpG context (0) or in it (1), then position, then reference and read
/// base.
const fn platypus_at(end: usize, cpg: usize, position: usize, reference: u8, read: u8) -> usize {
    (((end * 2 + cpg) * RANGE + position) * 4 + reference as usize) * 4 + read as usize
}
const PLATYPUS: usize = ENDS * 2 * RANGE * 16;

/// The number of read bases the CIGAR of `record` places, or `None` if it
/// places more bases than the read has, if its aligned bases reach past the
/// `bases` reference bases, or if the read has not one quality per base.
fn read_length(record: &Record, bases: usize) -> Option<usize> {
    if record.qualities.len() != record.sequence.len() {
        return None;
    }
    let (mut q, mut k) = (0usize, 0usize);
    for op in &record.cigar {
        let len = op.len as usize;
        match op.kind {
            CigarKind::SoftClip | CigarKind::Insertion => q += len,
            CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                q += len;
                k += len;
                if k > bases {
                    return None;
                }
            }
            CigarKind::Deletion => k += len,
            CigarKind::Skip | CigarKind::HardClip | CigarKind::Pad => {}
        }
        if q > record.sequence.len() {
            return None;
        }
    }
    Some(q)
}

/// Whether reference base `on` is in CpG context: a `C` followed by a `G`,
/// or a `G` after a `C`, with the bases next to the read where they are
/// known; not where the base it needs is not known. Without branches on the
/// bases, which follow no pattern.
fn in_cpg(reference: &AlignedReference<'_>, on: usize) -> bool {
    let bases = reference.bases;
    let previous = match on.checked_sub(1) {
        None => reference.before.unwrap_or(b'N'),
        Some(before) => bases[before],
    };
    let next = bases
        .get(on + 1)
        .copied()
        .unwrap_or(reference.after.unwrap_or(b'N'));
    let base = symbol(bases[on]);
    ((base == C) & (symbol(next) == G)) | ((base == G) & (symbol(previous) == C))
}

/// A read base to count.
#[derive(Clone, Copy)]
struct Base {
    /// The base as the read has it.
    read: u8,
    /// The index of the reference base under it.
    on: usize,
    quality: u8,
    /// Its position from the 5' end of the molecule.
    five: usize,
}

/// The counts of PMDtools' files.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Pmdtools {
    treatment: Treatment,
    min_base_quality: u8,
    /// Per end, position and read base: reference `C` at the 5' end and `G`
    /// at the 3' end, those the treatment counts.
    deamination: [[[u64; 4]; RANGE]; ENDS],
    platypus: Box<[u64; PLATYPUS]>,
    /// Reads with reference `C` at position 0 of the 5' end showing `C`, and
    /// showing `T`.
    first: [u64; 2],
    /// Reads left out because PMDtools leaves them out.
    left_out: u64,
}

impl Pmdtools {
    /// Counters for a run with this treatment. Bases of a quality below
    /// `min_base_quality` do not count, as with PMDtools' `-q`.
    pub fn new(treatment: Treatment, min_base_quality: u8) -> Self {
        Self {
            treatment,
            min_base_quality,
            deamination: [[[0; 4]; RANGE]; ENDS],
            platypus: Box::new([0; PLATYPUS]),
            first: [0; 2],
            left_out: 0,
        }
    }

    /// Counters for the same run, none counted.
    pub fn empty_like(&self) -> Self {
        Self::new(self.treatment, self.min_base_quality)
    }

    /// Adds what another thread has counted for the same run.
    pub fn add(&mut self, other: &Self) {
        for (mine, theirs) in self
            .deamination
            .iter_mut()
            .flatten()
            .flatten()
            .zip(other.deamination.iter().flatten().flatten())
        {
            *mine += theirs;
        }
        for (mine, theirs) in self.platypus.iter_mut().zip(other.platypus.iter()) {
            *mine += theirs;
        }
        for (mine, theirs) in self.first.iter_mut().zip(other.first) {
            *mine += theirs;
        }
        self.left_out += other.left_out;
    }

    /// Reads left out of the files because PMDtools leaves them out: with
    /// hard clips, padding or skipped regions, or fewer than two base
    /// qualities.
    pub const fn left_out(&self) -> u64 {
        self.left_out
    }

    /// Counts a read whose reference bases are `reference`.
    pub fn count(&mut self, record: &Record, reference: &AlignedReference<'_>) {
        let unsupported = record.cigar.iter().any(|op| {
            matches!(
                op.kind,
                CigarKind::HardClip | CigarKind::Pad | CigarKind::Skip
            )
        });
        let length = read_length(record, reference.bases.len());
        let Some(length) = length.filter(|_| !unsupported && record.qualities.len() >= 2) else {
            self.left_out += 1;
            return;
        };
        let reverse = record.strand() == Strand::Reverse;
        // Only the first and last RANGE bases of the read are counted, those
        // at indices below `head` and from `tail` on. Soft-clipped and
        // inserted bases have their positions but no reference base, so they
        // count nowhere.
        let head = length.min(RANGE);
        let tail = length.saturating_sub(RANGE).max(head);
        let (mut q, mut k) = (0usize, 0usize);
        for op in &record.cigar {
            let len = op.len as usize;
            match op.kind {
                CigarKind::SoftClip | CigarKind::Insertion => q += len,
                CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                    let base = |at: usize| Base {
                        read: record.sequence[at],
                        on: k + (at - q),
                        quality: record.qualities[at],
                        five: if reverse { length - 1 - at } else { at },
                    };
                    for at in q..(q + len).min(head) {
                        self.count_base(reference, reverse, base(at), length);
                    }
                    for at in q.max(tail)..q + len {
                        self.count_base(reference, reverse, base(at), length);
                    }
                    q += len;
                    k += len;
                }
                CigarKind::Deletion => k += len,
                CigarKind::Skip | CigarKind::HardClip | CigarKind::Pad => {}
            }
        }
    }

    /// Counts a read base of a read of `length` bases.
    #[inline]
    fn count_base(
        &mut self,
        reference: &AlignedReference<'_>,
        reverse: bool,
        base: Base,
        length: usize,
    ) {
        let (read, on_base) = (symbol(base.read), symbol(reference.bases[base.on]));
        if read >= 4 || on_base >= 4 || base.quality < self.min_base_quality {
            return;
        }
        // The same on both strands.
        let cpg = in_cpg(reference, base.on);
        let complement = if reverse { 3 } else { 0 };
        let (read, on_base) = (read ^ complement, on_base ^ complement);
        let five = base.five;
        let three = length - 1 - five;
        if five < RANGE {
            self.count_at::<0>(five, on_base, read, cpg);
            if five == 0 && on_base == C && (self.treatment != Treatment::Full || cpg) {
                match read {
                    C => self.first[0] += 1,
                    T => self.first[1] += 1,
                    _ => {}
                }
            }
        }
        if three < RANGE {
            self.count_at::<1>(three, on_base, read, cpg);
        }
    }

    /// Counts reference base `reference` and read base `read`, both of `A`,
    /// `C`, `G` and `T`, at `position` from end `END`; `cpg` if the
    /// reference base is known to be in CpG context.
    #[inline]
    fn count_at<const END: usize>(&mut self, position: usize, reference: u8, read: u8, cpg: bool) {
        let damaged = reference == [C, G][END];
        let column = usize::from(damaged & cpg);
        self.platypus[platypus_at(END, column, position, reference, read)] += 1;
        // Which of the C (5') or G (3') the treatment counts.
        let counted = match self.treatment {
            Treatment::None => true,
            Treatment::Half => (position == 0) | cpg,
            Treatment::Full => cpg,
        };
        self.deamination[END][position][usize::from(read)] += u64::from(damaged & counted);
    }

    /// Writes `deamination.txt` as PMDtools' `--deamination` writes it.
    pub fn write_deamination(&self, out: &mut dyn Write) -> io::Result<()> {
        writeln!(out, "z\t {}", pairs_text(&DEAMINATION_PAIRS, ""))?;
        let [five, three] = &self.deamination;
        for (position, ends) in five.iter().zip(three).enumerate() {
            write!(out, "{position}\t")?;
            for pair in DEAMINATION_PAIRS {
                let counts = if pair[0] == b'G' { ends.1 } else { ends.0 };
                let count = counts[BASE[pair[1] as usize] as usize];
                if count == 0 {
                    out.write_all(b"0.00000\t")?;
                } else {
                    let total: u64 = counts.iter().sum();
                    write!(
                        out,
                        "{}\t",
                        python_format::round(count as f64 / total as f64, 5)
                    )?;
                }
            }
            out.write_all(b"\n")?;
        }
        Ok(())
    }

    /// Writes `platypus.txt` as PMDtools' `--platypus` writes it.
    pub fn write_platypus(&self, out: &mut dyn Write) -> io::Result<()> {
        out.write_all(b"z\t")?;
        for suffix in ["5", "3", "_CpG_5", "_CpG_3"] {
            for pair in PLATYPUS_PAIRS {
                write!(out, "{}{suffix}\t", String::from_utf8_lossy(pair))?;
            }
        }
        out.write_all(b"\n")?;
        for position in 0..RANGE {
            write!(out, "{position}\t")?;
            for (cpg, end) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
                for pair in PLATYPUS_PAIRS {
                    let (reference, read) = (BASE[pair[0] as usize], BASE[pair[1] as usize]);
                    let count = self.platypus[platypus_at(end, cpg, position, reference, read)];
                    if count == 0 {
                        out.write_all(b"0\t")?;
                    } else {
                        let total: u64 = (0..4)
                            .map(|read| {
                                self.platypus[platypus_at(end, cpg, position, reference, read)]
                            })
                            .sum();
                        write!(
                            out,
                            "{}\t",
                            python_format::round(count as f64 / total as f64, 4)
                        )?;
                    }
                }
            }
            out.write_all(b"\n")?;
        }
        Ok(())
    }

    /// Writes `first.txt`, the line of PMDtools' `--first` as it was meant
    /// to be.
    pub fn write_first(&self, out: &mut dyn Write) -> io::Result<()> {
        let [c, t] = self.first;
        let n = c + t;
        let (frequency, error) = if n == 0 {
            (f64::NAN, f64::NAN)
        } else {
            let f = t as f64 / n as f64;
            let error = if f == 0.0 {
                f64::NAN
            } else {
                (f * (1.0 - f) / n as f64).sqrt()
            };
            (f, error)
        };
        writeln!(
            out,
            "C>T_at_1st_position_and_SE: \t {} \t {}",
            python_format::repr(frequency),
            python_format::repr(error)
        )
    }

    /// Writes the [`FILES`] into `directory`, which must exist.
    pub fn write_to(&self, directory: &Path) -> io::Result<()> {
        for name in FILES {
            let mut out = BufWriter::new(std::fs::File::create(directory.join(name))?);
            match name {
                "deamination.txt" => self.write_deamination(&mut out)?,
                "platypus.txt" => self.write_platypus(&mut out)?,
                _ => self.write_first(&mut out)?,
            }
            out.flush()?;
        }
        Ok(())
    }
}

/// The pairs as the header names them, each followed by `suffix`, joined by
/// tabs.
fn pairs_text(pairs: &[&[u8; 2]], suffix: &str) -> String {
    pairs
        .iter()
        .map(|pair| format!("{}{suffix}", String::from_utf8_lossy(&pair[..])))
        .collect::<Vec<_>>()
        .join("\t")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::record::{Flags, parse_cigar};

    fn read(cigar: &str, sequence: &str) -> Record {
        Record {
            reference_id: Some(0),
            cigar: parse_cigar(cigar.as_bytes()).unwrap(),
            sequence: sequence.as_bytes().to_vec(),
            qualities: vec![30; sequence.len()],
            ..Record::default()
        }
    }

    #[test]
    fn reads_that_pmdtools_leaves_out_are_left_out() {
        let mut counts = Pmdtools::new(Treatment::None, 0);
        // PMDtools leaves out a read whose quality field in the SAM text has
        // fewer than two characters: `*`, and a read of one base.
        counts.count(&read("1M", "T"), &AlignedReference::new(b"C"));
        assert_eq!(counts.left_out(), 1);
        counts.count(&read("2M", "TA"), &AlignedReference::new(b"CA"));
        assert_eq!((counts.left_out(), counts.first), (1, [0, 1]));
        let mut without = read("2M", "TA");
        without.qualities.clear();
        counts.count(&without, &AlignedReference::new(b"CA"));
        counts.count(&read("1H2M", "TA"), &AlignedReference::new(b"CA"));
        counts.count(&read("1M3N1M", "TA"), &AlignedReference::new(b"CA"));
        assert_eq!((counts.left_out(), counts.first), (4, [0, 1]));
    }

    #[test]
    fn the_context_at_the_ends_of_a_read_comes_from_the_reference_next_to_it() {
        // A G at the first base after a reference C, and a C at the last base
        // before a reference G: both in CpG context, so counted after full
        // UDG, G>A at 3' position 3 and C>T at 5' position 3.
        let mut counts = Pmdtools::new(Treatment::Full, 0);
        let reference = AlignedReference {
            before: Some(b'C'),
            after: Some(b'g'),
            ..AlignedReference::new(b"GAAC")
        };
        counts.count(&read("4M", "AAAT"), &reference);
        assert_eq!(counts.deamination[1][3], [1, 0, 0, 0]);
        assert_eq!(counts.deamination[0][3], [0, 0, 0, 1]);
        // Without the bases next to the read, the context is not known and
        // neither counts.
        let mut unknown = Pmdtools::new(Treatment::Full, 0);
        unknown.count(&read("4M", "AAAT"), &AlignedReference::new(b"GAAC"));
        assert_eq!(unknown.deamination, [[[0; 4]; RANGE]; ENDS]);
    }

    #[test]
    fn a_base_of_the_lowest_quality_counts_and_one_below_does_not() {
        // As PMDtools' -q 20: a base below 20 is left out.
        let mut counts = Pmdtools::new(Treatment::None, 20);
        let mut low = read("3M", "TTA");
        low.qualities = vec![20, 19, 30];
        counts.count(&low, &AlignedReference::new(b"CCA"));
        assert_eq!(counts.deamination[0][0], [0, 0, 0, 1]);
        assert_eq!(counts.deamination[0][1], [0; 4]);
        assert_eq!(counts.first, [0, 1]);
    }

    #[test]
    fn a_long_read_counts_its_first_and_last_range_positions() {
        // 70 bases over 63 reference C: 5 clipped, 30 aligned, a deletion,
        // 30 aligned, 2 inserted, 3 clipped. A at read index 29, the last of
        // the 5' end; T at 40, the last of the 3' end, at 64, its first
        // aligned base, and at 30 and 39, just past each end.
        let mut sequence = vec![b'C'; 70];
        sequence[29] = b'A';
        for t in [30, 39, 40, 64] {
            sequence[t] = b'T';
        }
        let sequence = String::from_utf8(sequence).unwrap();
        let reference = vec![b'C'; 63];
        let reference = AlignedReference::new(&reference);
        let at = |end, position, reference, read| platypus_at(end, 0, position, reference, read);
        // The ends of the reverse read are those of the forward read swapped,
        // and its bases are complemented.
        let (a, c, g, t) = (0, C, G, T);
        for (reverse, [five, three], [c, a, t]) in
            [(false, [0, 1], [c, a, t]), (true, [1, 0], [g, t, a])]
        {
            let mut counts = Pmdtools::new(Treatment::None, 0);
            let mut record = read("5S30M3D30M2I3S", &sequence);
            if reverse {
                record.flags = Flags(Flags::REVERSE);
            }
            counts.count(&record, &reference);
            let mut expected = vec![0; PLATYPUS];
            for position in 5..RANGE {
                expected[at(five, position, c, c)] += 1;
                expected[at(three, position, c, c)] += 1;
            }
            for (end, position, read) in [(five, 29, a), (three, 29, t), (three, 5, t)] {
                expected[at(end, position, c, c)] -= 1;
                expected[at(end, position, c, read)] += 1;
            }
            assert_eq!(*counts.platypus, *expected, "reverse: {reverse}");
        }
    }
}
