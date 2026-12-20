//! The tables of mapDamage 2.2.3: `misincorporation.txt`, `dnacomp.txt`,
//! `lgdistribution.txt`, `5pCtoT_freq.txt` and `3pGtoA_freq.txt`.
//!
//! Reads are walked with [`MapDamageView`], mapDamage's position convention,
//! and counted as mapDamage counts them:
//!
//! * per reference sequence, end, strand and position, the first [`LENGTH`]
//!   columns from each end. A column counts if its read and reference bytes
//!   are both `A`, `C`, `G`, `T` or the gap: the reference base once in its
//!   column, and the pair once more if the two differ. So a deleted base
//!   counts as a reference base, and an `N` in read or reference counts not
//!   at all.
//! * each soft clip of `n` bases once at the positions 1 to `n` of its end, up
//!   to [`LENGTH`], in the column `S`.
//! * the span of the alignment on the reference of each read without the
//!   flag `paired`, per strand.
//! * for `dnacomp.txt`, per reference sequence, end and strand, the bases
//!   `A`, `C`, `G` and `T` of the aligned part of the read, without its soft
//!   clips and whatever their quality, at the first [`LENGTH`] positions from
//!   each end, and the [`AROUND`] reference bases on each side of the aligned
//!   part. At the 5' end the reference bases have the positions -10 to -1 and
//!   the read bases 1 to 70; at the 3' end the read bases have -70 to -1 and
//!   the reference bases 1 to 10. Lowercase bases count as uppercase.
//!
//! The frequency files are written as mapDamage's R script writes them: for
//! the first [`READPLOT`] positions of one end, the count of `C>T` (at the 5'
//! end) or `G>A` (at the 3' end) of all reference sequences and both strands
//! divided by the count of the reference base, 0 where that is 0. The numbers
//! are formatted by [`r_format`].
//!
//! What the files say about the run differs from mapDamage's in the first
//! comment line, which names this program, and in the second when the bases
//! of the reference came from the `MD` tags. The lengths are written in order,
//! where mapDamage writes them in the order it first saw them.

use std::borrow::Cow;
use std::collections::BTreeMap;
use std::io::{self, BufWriter, Write};
use std::path::Path;
use std::sync::Arc;

use crate::filter::Masked;
use crate::r_format;
use crate::record::{CigarKind, CigarOp, Record, Strand};
use crate::view::{
    AlignedReference, AlignmentView, Column, ColumnKind, EventSink, MapDamageView, ReadSummary,
    WalkError,
};

/// The release of mapDamage whose files are written.
pub const VERSION: &str = "2.2.3";

/// Positions from each end in `misincorporation.txt`, mapDamage's default of
/// `--length`.
pub const LENGTH: u32 = 70;

/// Positions in the frequency files, mapDamage's default of `--readplot`.
pub const READPLOT: u32 = 25;

/// Reference bases on each side of a read in `dnacomp.txt`, mapDamage's
/// default of `--around`.
pub const AROUND: u32 = 10;

/// The files, in the order they are written. `dnacomp.txt` needs the
/// reference bases next to the reads, so it is written only when the bases
/// came from a reference file.
pub const FILES: [&str; 5] = [
    "misincorporation.txt",
    "dnacomp.txt",
    "lgdistribution.txt",
    "5pCtoT_freq.txt",
    "3pGtoA_freq.txt",
];

/// The name of the folder mapDamage writes into for an input: `results_`
/// and the file name without its last extension. Standard input, `-`, gives
/// `results_stdin`.
pub fn folder(input: &str) -> String {
    if input == "-" {
        return "results_stdin".to_owned();
    }
    let name = Path::new(input)
        .file_name()
        .map_or(Cow::Borrowed(input), |name| name.to_string_lossy());
    // As Python's `os.path.splitext`: a dot at the start is not an extension.
    let stem = match name.rfind('.') {
        Some(dot) if name[..dot].bytes().any(|byte| byte != b'.') => &name[..dot],
        _ => &name[..],
    };
    format!("results_{stem}")
}

/// The symbols that count: `A`, `C`, `G`, `T` and the gap.
const SYMBOLS: usize = 5;
const NOT_COUNTED: u8 = SYMBOLS as u8;

/// A byte as the index of its symbol, or [`NOT_COUNTED`]. The view has
/// folded the bases to uppercase.
const SYMBOL: [u8; 256] = {
    let mut symbol = [NOT_COUNTED; 256];
    let symbols = *b"ACGT-";
    let mut index = 0;
    while index < SYMBOLS {
        symbol[symbols[index] as usize] = index as u8;
        index += 1;
    }
    symbol
};

/// Counters of one position: one for every pair of reference and read
/// symbol, at `reference * SYMBOLS + read`, then that of the soft clips.
const CELLS: usize = SYMBOLS * SYMBOLS + 1;
const CLIPPED: usize = CELLS - 1;

/// The counters of `misincorporation.txt` for one reference sequence: per
/// end (3' first, as written), then strand (`+` first), then position.
const MISINCORPORATION: usize = 2 * 2 * LENGTH as usize * CELLS;

/// Rows of `dnacomp.txt` per reference sequence, end and strand.
const ROWS: usize = (AROUND + LENGTH) as usize;

/// The counters of one reference sequence: those of `misincorporation.txt`,
/// then those of `dnacomp.txt`, per end and strand as above, then row in the
/// order of the file, then base.
const PER_REFERENCE: usize = MISINCORPORATION + 2 * 2 * ROWS * 4;

/// Where the counters of `A` in a row of `dnacomp.txt` are.
#[inline]
const fn row(end: usize, strand: usize, row: usize) -> usize {
    MISINCORPORATION + ((end * 2 + strand) * ROWS + row) * 4
}

/// The index of a base of `dnacomp.txt` among `A`, `C`, `G`, `T`, from a byte
/// of either case; 4 for every other byte. The complement of index `i` is
/// `i ^ 3`.
const BASE_INDEX: [u8; 256] = {
    let mut table = [4; 256];
    let mut i = 0;
    while i < 4 {
        table[b"ACGT"[i] as usize] = i as u8;
        table[b"acgt"[i] as usize] = i as u8;
        i += 1;
    }
    table
};

const THREE_PRIME: usize = 0;
const FIVE_PRIME: usize = 1;

/// Where the counters of a position start.
#[inline]
const fn at(end: usize, strand: usize, position: usize) -> usize {
    ((end * 2 + strand) * LENGTH as usize + position) * CELLS
}

/// The cell of a pair of symbols, given as bytes.
const fn cell(reference: u8, read: u8) -> usize {
    SYMBOL[reference as usize] as usize * SYMBOLS + SYMBOL[read as usize] as usize
}

/// The columns of `misincorporation.txt` after `Total`, in mapDamage's order.
const MUTATIONS: [(&str, usize); 21] = [
    ("G>A", cell(b'G', b'A')),
    ("C>T", cell(b'C', b'T')),
    ("A>G", cell(b'A', b'G')),
    ("T>C", cell(b'T', b'C')),
    ("A>C", cell(b'A', b'C')),
    ("A>T", cell(b'A', b'T')),
    ("C>G", cell(b'C', b'G')),
    ("C>A", cell(b'C', b'A')),
    ("T>G", cell(b'T', b'G')),
    ("T>A", cell(b'T', b'A')),
    ("G>C", cell(b'G', b'C')),
    ("G>T", cell(b'G', b'T')),
    ("A>-", cell(b'A', b'-')),
    ("T>-", cell(b'T', b'-')),
    ("C>-", cell(b'C', b'-')),
    ("G>-", cell(b'G', b'-')),
    ("->A", cell(b'-', b'A')),
    ("->T", cell(b'-', b'T')),
    ("->C", cell(b'-', b'C')),
    ("->G", cell(b'-', b'G')),
    ("S", CLIPPED),
];

/// How often a reference base was counted at a position: under any symbol
/// of the read.
fn reference_base(counters: &[u64], base: u8) -> u64 {
    let first = cell(base, b'A');
    counters[first..first + SYMBOLS].iter().sum()
}

const fn strand_index(strand: Strand) -> usize {
    match strand {
        Strand::Forward => 0,
        Strand::Reverse => 1,
    }
}

/// The counts of mapDamage's tables.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MapDamage {
    /// The names of the reference sequences of the header, in its order.
    names: Arc<[String]>,
    /// The counters of each reference sequence, once it has a read.
    tables: Vec<Option<Box<[u64]>>>,
    /// Reads without the flag `paired` per strand and span on the reference.
    lengths: [BTreeMap<u64, u64>; 2],
}

/// Takes the columns of one read into the counters of its reference.
struct Sink<'a> {
    counters: &'a mut [u64],
    strand: usize,
    span: u64,
}

impl EventSink for Sink<'_> {
    #[inline]
    fn column(&mut self, column: &Column) {
        let (pos5, pos3) = (column.pos5 as usize, column.pos3 as usize);
        let what = if column.kind == ColumnKind::SoftClip {
            CLIPPED
        } else {
            let (reference, read) = (
                SYMBOL[column.reference as usize],
                SYMBOL[column.read as usize],
            );
            if reference == NOT_COUNTED || read == NOT_COUNTED {
                return;
            }
            usize::from(reference) * SYMBOLS + usize::from(read)
        };
        if pos5 < LENGTH as usize {
            self.counters[at(FIVE_PRIME, self.strand, pos5) + what] += 1;
        }
        if pos3 < LENGTH as usize {
            self.counters[at(THREE_PRIME, self.strand, pos3) + what] += 1;
        }
    }

    fn read(&mut self, summary: &ReadSummary) {
        self.span = summary.reference_span;
    }

    fn window(&self) -> Option<u32> {
        Some(LENGTH)
    }
}

/// Counts the bases of `dnacomp.txt` of one read into the counters of its
/// reference sequence.
fn compose(counters: &mut [u64], record: &Record, reference: &AlignedReference<'_>, strand: usize) {
    let clip = |ops: &mut dyn Iterator<Item = &CigarOp>| -> usize {
        ops.skip_while(|op| op.kind == CigarKind::HardClip)
            .take_while(|op| op.kind == CigarKind::SoftClip)
            .map(|op| op.len as usize)
            .sum()
    };
    let left = clip(&mut record.cigar.iter());
    let right = clip(&mut record.cigar.iter().rev());
    let sequence = &record.sequence;
    let aligned = sequence
        .get(left..sequence.len().saturating_sub(right))
        .unwrap_or_default();
    let reverse = strand == 1;
    let complement = if reverse { 3 } else { 0 };
    let length = LENGTH as usize;
    let around = AROUND as usize;
    let block = |end| row(end, strand, 0)..row(end, strand, ROWS);
    let (three, five) = counters.split_at_mut(block(FIVE_PRIME).start);
    let three = &mut three[block(THREE_PRIME)];
    let five = &mut five[..ROWS * 4];
    let add = |rows: &mut [u64], at: usize, byte: u8| {
        let base = BASE_INDEX[byte as usize] as usize;
        if base < 4 {
            rows[at * 4 + (base ^ complement)] += 1;
        }
    };
    // The read bases from each end of the molecule: rows `around` on for
    // positions 1 to 70 at the 5' end, rows 69 down to 0 for -1 to -70 at the
    // 3' end. The 5' end of a reverse read is its last aligned base.
    let n = aligned.len().min(length);
    for k in 0..n {
        let (first, last) = if reverse {
            (aligned[aligned.len() - 1 - k], aligned[k])
        } else {
            (aligned[k], aligned[aligned.len() - 1 - k])
        };
        add(five, around + k, first);
        add(three, length - 1 - k, last);
    }
    // The reference bases, the nearest first: before the 5' end in rows
    // `around - 1` down to 0 (positions -1 to -10), after the 3' end in rows
    // 70 on (positions 1 to 10). The left flank is stored in reference order,
    // so its nearest base is its last; the 5' end of a reverse read is on the
    // right.
    let left = reference.left;
    for k in 0..left.len().min(around) {
        let byte = left[left.len() - 1 - k];
        if reverse {
            add(three, length + k, byte);
        } else {
            add(five, around - 1 - k, byte);
        }
    }
    let right = reference.right;
    for (k, &byte) in right.iter().take(around).enumerate() {
        if reverse {
            add(five, around - 1 - k, byte);
        } else {
            add(three, length + k, byte);
        }
    }
}

/// What the comment lines of the files say about the run.
#[derive(Clone, Copy, Debug)]
pub struct About<'a> {
    /// The version of this program.
    pub version: &'a str,
    /// The input as given.
    pub input: &'a str,
    /// The reference as given, if one was.
    pub reference: Option<&'a str>,
    /// Bases of a lower quality were not counted.
    pub min_base_quality: u8,
}

impl About<'_> {
    fn head(&self, out: &mut dyn Write) -> io::Result<()> {
        writeln!(
            out,
            "# table produced by damageprofiler-rs {} in the layout of mapDamage version {VERSION}",
            self.version
        )?;
        match self.reference {
            Some(reference) => writeln!(
                out,
                "# using mapped file {} and {reference} as reference file",
                self.input
            ),
            None => writeln!(
                out,
                "# using mapped file {} and the MD tags of its reads as reference",
                self.input
            ),
        }
    }
}

impl MapDamage {
    /// Counters for the reference sequences of a header, by their names in
    /// its order.
    pub fn new(names: Arc<[String]>) -> Self {
        Self {
            tables: vec![None; names.len()],
            names,
            lengths: [BTreeMap::new(), BTreeMap::new()],
        }
    }

    /// Counters for the same reference sequences, none counted.
    pub fn empty_like(&self) -> Self {
        Self::new(Arc::clone(&self.names))
    }

    /// Counts a read. Bases of a quality below `min_base_quality` count as
    /// mapDamage's `-Q` has them count: not at all, but they keep their
    /// position. A read without a reference sequence in the header is not
    /// counted.
    pub fn count(
        &mut self,
        record: &Record,
        reference: &AlignedReference<'_>,
        min_base_quality: u8,
    ) -> Result<(), WalkError> {
        let Some(table) = record
            .reference_id
            .and_then(|id| self.tables.get_mut(id as usize))
        else {
            return Ok(());
        };
        let counters = table.get_or_insert_with(|| vec![0; PER_REFERENCE].into_boxed_slice());
        let strand = strand_index(record.strand());
        let mut sink = Sink {
            counters,
            strand,
            span: 0,
        };
        if min_base_quality == 0 {
            MapDamageView.walk(record, reference, &mut sink)?;
        } else {
            MapDamageView.walk(
                record,
                reference,
                &mut Masked {
                    sink: &mut sink,
                    min_base_quality,
                },
            )?;
        }
        let span = sink.span;
        compose(sink.counters, record, reference, strand);
        if !record.flags.is_paired() {
            *self.lengths[strand].entry(span).or_insert(0) += 1;
        }
        Ok(())
    }

    /// Adds what another thread has counted for the same header.
    pub fn add(&mut self, other: &Self) {
        for (mine, theirs) in self.tables.iter_mut().zip(&other.tables) {
            let Some(theirs) = theirs else { continue };
            match mine {
                Some(mine) => {
                    for (mine, theirs) in mine.iter_mut().zip(theirs.iter()) {
                        *mine += theirs;
                    }
                }
                None => *mine = Some(theirs.clone()),
            }
        }
        for (mine, theirs) in self.lengths.iter_mut().zip(&other.lengths) {
            for (span, reads) in theirs {
                *mine.entry(*span).or_insert(0) += reads;
            }
        }
    }

    /// Writes `misincorporation.txt`: a row for every reference sequence of
    /// the header in the order of their names, end, strand and position.
    /// Reference sequences of the same name are counted together.
    pub fn write_misincorporation(&self, about: &About<'_>, out: &mut dyn Write) -> io::Result<()> {
        self.head_of_tables(about, out)?;
        write!(out, "Chr\tEnd\tStd\tPos\tA\tC\tG\tT\tTotal")?;
        for (name, _) in MUTATIONS {
            write!(out, "\t{name}")?;
        }
        writeln!(out)?;

        let mut sums = [0u64; CELLS];
        for (name, tables) in self.by_name() {
            for (end, end_name) in [(THREE_PRIME, "3p"), (FIVE_PRIME, "5p")] {
                for (strand, strand_name) in [(0, '+'), (1, '-')] {
                    for position in 0..LENGTH as usize {
                        let start = at(end, strand, position);
                        sums.fill(0);
                        for table in &tables {
                            for (sum, count) in sums.iter_mut().zip(&table[start..start + CELLS]) {
                                *sum += count;
                            }
                        }
                        let bases = b"ACGT".map(|base| reference_base(&sums, base));
                        write!(out, "{name}\t{end_name}\t{strand_name}\t{}", position + 1)?;
                        for count in bases {
                            write!(out, "\t{count}")?;
                        }
                        write!(out, "\t{}", bases.iter().sum::<u64>())?;
                        for (_, cell) in MUTATIONS {
                            write!(out, "\t{}", sums[cell])?;
                        }
                        writeln!(out)?;
                    }
                }
            }
        }
        Ok(())
    }

    /// Writes `dnacomp.txt`: a row for every reference sequence of the header
    /// in the order of their names, end, strand and position. Reference
    /// sequences of the same name are counted together.
    pub fn write_dnacomp(&self, about: &About<'_>, out: &mut dyn Write) -> io::Result<()> {
        self.head_of_tables(about, out)?;
        writeln!(out, "Chr\tEnd\tStd\tPos\tA\tC\tG\tT\tTotal")?;
        let length = i64::from(LENGTH);
        let around = i64::from(AROUND);
        for (name, tables) in self.by_name() {
            for (end, end_name) in [(THREE_PRIME, "3p"), (FIVE_PRIME, "5p")] {
                let positions: Vec<i64> = if end == THREE_PRIME {
                    (-length..0).chain(1..=around).collect()
                } else {
                    (-around..0).chain(1..=length).collect()
                };
                for (strand, strand_name) in [(0, '+'), (1, '-')] {
                    for (at, position) in positions.iter().enumerate() {
                        let start = row(end, strand, at);
                        let mut bases = [0u64; 4];
                        for table in &tables {
                            for (sum, count) in bases.iter_mut().zip(&table[start..start + 4]) {
                                *sum += count;
                            }
                        }
                        write!(out, "{name}\t{end_name}\t{strand_name}\t{position}")?;
                        for count in bases {
                            write!(out, "\t{count}")?;
                        }
                        writeln!(out, "\t{}", bases.iter().sum::<u64>())?;
                    }
                }
            }
        }
        Ok(())
    }

    /// The counters of each name, the names in order.
    fn by_name(&self) -> BTreeMap<&str, Vec<&[u64]>> {
        let mut by_name: BTreeMap<&str, Vec<&[u64]>> = BTreeMap::new();
        for (name, table) in self.names.iter().zip(&self.tables) {
            let tables = by_name.entry(name).or_default();
            tables.extend(table.as_deref());
        }
        by_name
    }

    /// The comment lines of `misincorporation.txt` and `dnacomp.txt`.
    fn head_of_tables(&self, about: &About<'_>, out: &mut dyn Write) -> io::Result<()> {
        about.head(out)?;
        if about.min_base_quality > 0 {
            writeln!(
                out,
                "# Bases with a Phred score < {} were filtered out",
                about.min_base_quality
            )?;
        }
        writeln!(
            out,
            "# Chr: reference from sam/bam header, End: from which termini of DNA sequences, \
             Std: strand of reads"
        )
    }

    /// Writes `lgdistribution.txt`: the reads without the flag `paired` per
    /// strand and span on the reference, `+` first, then by span.
    pub fn write_lgdistribution(&self, about: &About<'_>, out: &mut dyn Write) -> io::Result<()> {
        about.head(out)?;
        if about.min_base_quality > 0 {
            writeln!(
                out,
                "# Quality filtering of bases with a Phred score < {}",
                about.min_base_quality
            )?;
        }
        writeln!(out, "# Std: strand of reads")?;
        // The space is mapDamage's.
        writeln!(out, "Std\tLength\tOccurences ")?;
        for (lengths, strand) in self.lengths.iter().zip(['+', '-']) {
            for (span, reads) in lengths {
                writeln!(out, "{strand}\t{span}\t{reads}")?;
            }
        }
        Ok(())
    }

    /// The frequency of `C>T` at the first [`READPLOT`] positions of the 5'
    /// end, or of `G>A` at the 3' end, of all reference sequences and both
    /// strands, as `(count, of)`.
    pub fn damage(&self, five_prime: bool) -> Vec<(u64, u64)> {
        let (end, reference, read) = if five_prime {
            (FIVE_PRIME, b'C', b'T')
        } else {
            (THREE_PRIME, b'G', b'A')
        };
        (0..READPLOT as usize)
            .map(|position| {
                let mut pair = (0, 0);
                for table in self.tables.iter().flatten() {
                    for strand in 0..2 {
                        let counters = &table[at(end, strand, position)..][..CELLS];
                        pair.0 += counters[cell(reference, read)];
                        pair.1 += reference_base(counters, reference);
                    }
                }
                pair
            })
            .collect()
    }

    /// Writes `5pCtoT_freq.txt` or `3pGtoA_freq.txt`.
    pub fn write_frequencies(&self, five_prime: bool, out: &mut dyn Write) -> io::Result<()> {
        writeln!(out, "pos\t{}", if five_prime { "5pC>T" } else { "3pG>A" })?;
        for (position, (count, of)) in self.damage(five_prime).into_iter().enumerate() {
            // R divides 0 by 0 to NaN, which mapDamage writes as 0.
            let fraction = if of == 0 {
                "0".to_owned()
            } else {
                r_format::write_table(count as f64 / of as f64)
            };
            writeln!(out, "{}\t{fraction}", position + 1)?;
        }
        Ok(())
    }

    /// The [`FILES`] that are written: all of them with a reference file,
    /// all but `dnacomp.txt` without.
    pub fn files(with_reference: bool) -> impl Iterator<Item = &'static str> {
        FILES
            .into_iter()
            .filter(move |&name| with_reference || name != "dnacomp.txt")
    }

    /// Writes the [`files`](Self::files) into `directory`, which must exist.
    pub fn write_to(&self, directory: &Path, about: &About<'_>) -> io::Result<()> {
        for name in Self::files(about.reference.is_some()) {
            let mut out = BufWriter::new(std::fs::File::create(directory.join(name))?);
            match name {
                "misincorporation.txt" => self.write_misincorporation(about, &mut out)?,
                "dnacomp.txt" => self.write_dnacomp(about, &mut out)?,
                "lgdistribution.txt" => self.write_lgdistribution(about, &mut out)?,
                _ => self.write_frequencies(name.starts_with("5p"), &mut out)?,
            }
            out.flush()?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::record::{Flags, parse_cigar};

    fn read(reference_id: u32, cigar: &str, sequence: &str, flags: u16) -> Record {
        Record {
            flags: Flags(flags),
            reference_id: Some(reference_id),
            cigar: parse_cigar(cigar.as_bytes()).unwrap(),
            sequence: sequence.as_bytes().to_vec(),
            ..Record::default()
        }
    }

    fn names(names: &[&str]) -> Arc<[String]> {
        names.iter().map(|name| (*name).to_owned()).collect()
    }

    const ABOUT: About<'static> = About {
        version: "9.9.9",
        input: "in.bam",
        reference: Some("ref.fa"),
        min_base_quality: 0,
    };

    fn text(write: impl FnOnce(&mut Vec<u8>) -> io::Result<()>) -> String {
        let mut out = Vec::new();
        write(&mut out).unwrap();
        String::from_utf8(out).unwrap()
    }

    /// The rows of `misincorporation.txt` for a reference, end and strand,
    /// without those columns.
    fn rows(table: &str, chr: &str, end: &str, strand: &str, positions: usize) -> Vec<String> {
        table
            .lines()
            .filter(|line| line.starts_with(&format!("{chr}\t{end}\t{strand}\t")))
            .take(positions)
            .map(|line| line.splitn(4, '\t').nth(3).unwrap().to_owned())
            .collect()
    }

    #[test]
    fn the_folder_is_named_after_the_input() {
        assert_eq!(folder("data/JK2067.bam"), "results_JK2067");
        assert_eq!(folder("a.b.sam"), "results_a.b");
        assert_eq!(folder("noext"), "results_noext");
        assert_eq!(folder(".hidden"), "results_.hidden");
        assert_eq!(folder("-"), "results_stdin");
    }

    #[test]
    fn a_read_is_counted_from_both_ends() {
        let mut counts = MapDamage::new(names(&["chr1"]));
        // C>T at the 5' end, an insertion of G, a deleted C, and a clipped A.
        let reference = AlignedReference::new(b"CCGCT");
        counts
            .count(&read(0, "3M1I1D1M1S", "TCGGTA", 0), &reference, 0)
            .unwrap();
        let table = text(|out| counts.write_misincorporation(&ABOUT, out));
        // Columns: Pos A C G T Total, then the mutations of MUTATIONS.
        let five: Vec<String> = rows(&table, "chr1", "5p", "+", 6);
        let zeros = |n: usize| "\t0".repeat(n);
        assert_eq!(
            five,
            [
                format!("1\t0\t1\t0\t0\t1\t0\t1{}", zeros(19)),
                format!("2\t0\t1\t0\t0\t1{}", zeros(21)),
                format!("3\t0\t0\t1\t0\t1{}", zeros(21)),
                format!("4\t0\t0\t0\t0\t0{}\t1{}", zeros(19), zeros(1)),
                format!("5\t0\t1\t0\t0\t1{}\t1{}", zeros(14), zeros(6)),
                format!("6\t0\t0\t0\t1\t1{}", zeros(21)),
            ]
        );
        // The clip is at the 3' end, at its first position only.
        let three = rows(&table, "chr1", "3p", "+", 2);
        assert_eq!(three[0], format!("1\t0\t0\t0\t1\t1{}\t1", zeros(20)));
        assert_eq!(
            three[1],
            format!("2\t0\t1\t0\t0\t1{}\t1{}", zeros(14), zeros(6))
        );
        assert!(
            rows(&table, "chr1", "5p", "-", 70)
                .iter()
                .all(|row| row.ends_with(&zeros(26)))
        );
        assert_eq!(table.lines().count(), 4 + 4 * 70);

        let lengths = text(|out| counts.write_lgdistribution(&ABOUT, out));
        assert!(
            lengths.ends_with("Std\tLength\tOccurences \n+\t5\t1\n"),
            "{lengths}"
        );
    }

    #[test]
    fn the_tables_are_written_by_name_and_merged_by_name() {
        let mut counts = MapDamage::new(names(&["b", "a", "b"]));
        let reference = AlignedReference::new(b"C");
        counts.count(&read(0, "1M", "T", 0), &reference, 0).unwrap();
        counts.count(&read(2, "1M", "T", 0), &reference, 0).unwrap();
        let table = text(|out| counts.write_misincorporation(&ABOUT, out));
        let chromosomes: Vec<&str> = table
            .lines()
            .skip(4)
            .map(|line| line.split('\t').next().unwrap())
            .collect();
        assert_eq!(chromosomes.len(), 2 * 4 * 70);
        assert!(chromosomes[..280].iter().all(|name| *name == "a"));
        assert!(chromosomes[280..].iter().all(|name| *name == "b"));
        assert_eq!(
            rows(&table, "b", "5p", "+", 1)[0],
            format!("1\t0\t2\t0\t0\t2\t0\t2{}", "\t0".repeat(19))
        );
    }

    #[test]
    fn reads_of_pairs_have_no_length_and_spans_are_in_order() {
        let mut counts = MapDamage::new(names(&["chr1"]));
        for (cigar, flags) in [
            ("3M", Flags::REVERSE),
            ("2M", 0),
            ("1M2N1M", 0),
            ("3M", 0),
            ("2M", Flags::PAIRED),
        ] {
            let sequence = "A".repeat(if cigar == "1M2N1M" {
                2
            } else {
                cigar[..1].parse().unwrap()
            });
            let bases = sequence.as_bytes().to_vec();
            counts
                .count(
                    &read(0, cigar, &sequence, flags),
                    &AlignedReference::new(&bases),
                    0,
                )
                .unwrap();
        }
        let lengths = text(|out| counts.write_lgdistribution(&ABOUT, out));
        assert_eq!(
            lengths,
            "# table produced by damageprofiler-rs 9.9.9 in the layout of mapDamage version 2.2.3\n\
             # using mapped file in.bam and ref.fa as reference file\n\
             # Std: strand of reads\n\
             Std\tLength\tOccurences \n\
             +\t2\t1\n\
             +\t3\t1\n\
             +\t4\t1\n\
             -\t3\t1\n"
        );
    }

    #[test]
    fn low_qualities_keep_their_place_but_do_not_count() {
        let mut counts = MapDamage::new(names(&["chr1"]));
        let mut record = read(0, "3M", "TTT", 0);
        record.qualities = vec![30, 10, 30];
        counts
            .count(&record, &AlignedReference::new(b"CCC"), 20)
            .unwrap();
        assert_eq!(counts.damage(true)[..4], [(1, 1), (0, 0), (1, 1), (0, 0)]);
        let about = About {
            min_base_quality: 20,
            reference: None,
            ..ABOUT
        };
        let table = text(|out| counts.write_misincorporation(&about, out));
        assert!(table.contains("\n# Bases with a Phred score < 20 were filtered out\n"));
        assert!(table.contains("in.bam and the MD tags of its reads as reference\n"));
        let lengths = text(|out| counts.write_lgdistribution(&about, out));
        assert!(lengths.contains("\n# Quality filtering of bases with a Phred score < 20\n"));
    }

    #[test]
    fn frequencies_are_written_as_r_writes_them() {
        let mut counts = MapDamage::new(names(&["x", "y"]));
        // Three Cs at the first position, one read as T; at the 3' end a G
        // read as A on the reverse strand of another reference sequence.
        for (id, sequence, flags) in [(0, "TA", 0), (0, "CA", 0), (1, "CA", 0)] {
            counts
                .count(
                    &read(id, "2M", sequence, flags),
                    &AlignedReference::new(b"CA"),
                    0,
                )
                .unwrap();
        }
        counts
            .count(
                &read(1, "2M", "TA", Flags::REVERSE),
                &AlignedReference::new(b"CA"),
                0,
            )
            .unwrap();
        let five = text(|out| counts.write_frequencies(true, out));
        let mut lines = five.lines();
        assert_eq!(lines.next(), Some("pos\t5pC>T"));
        assert_eq!(lines.next(), Some("1\t0.333333333333333"));
        assert_eq!(lines.next(), Some("2\t0"));
        assert_eq!(lines.count(), 23);
        let three = text(|out| counts.write_frequencies(false, out));
        assert!(three.starts_with("pos\t3pG>A\n1\t1\n2\t0\n"), "{three}");
    }

    #[test]
    fn threads_add_up_to_one() {
        let reads = [
            read(0, "2M", "TA", 0),
            read(1, "1S2M", "GTA", Flags::REVERSE),
            read(1, "2M", "CA", Flags::PAIRED),
        ];
        let reference = AlignedReference::new(b"CA");
        let mut one = MapDamage::new(names(&["x", "y"]));
        let mut parts = [one.empty_like(), one.empty_like()];
        for (index, record) in reads.iter().enumerate() {
            one.count(record, &reference, 0).unwrap();
            parts[index % 2].count(record, &reference, 0).unwrap();
        }
        let [mut first, second] = parts;
        first.add(&second);
        assert_eq!(first, one);
    }
}
