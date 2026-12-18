//! The `dp-1.1` view against what DamageProfiler 1.1 really wrote.
//!
//! The expected numbers are the golden files under `tests/golden/damageprofiler`,
//! produced by running the Java tool from its pinned container. This test walks
//! the same input with [`Dp11View`], tallies the columns the way the Java code
//! tallies characters, and compares three of its tables:
//!
//! * `misincorporation.txt`: reference composition and every substitution and
//!   indel column, per end, strand and position
//! * `DNA_composition_sample.txt`: read composition
//! * `lgdistribution.txt`: read lengths per strand
//!
//! and the set of edit distances in `editDistance.txt` (the Java tool writes
//! every count there as 0, so only the distances themselves can be compared).
//!
//! The reference under each read is cut from the fixture FASTA. Building it
//! from the `MD` tag as htsjdk does is issue M1-02; for these fixtures both
//! give the same bytes, which the golden cases `chrT-md` and
//! `chrT-no-md-with-reference` show for the Java tool itself.

mod common;

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs;
use std::path::Path;

use damageprofiler_core::record::{Record, Strand};
use damageprofiler_core::view::{
    AlignedReference, AlignmentView, Column, Dp11View, EventSink, ReadSummary,
};

/// DamageProfiler counts the first 100 positions from each end.
const WINDOW: u32 = 100;

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
enum End {
    Five,
    Three,
}

#[derive(Default)]
struct Tally {
    strand: Option<Strand>,
    /// (end, strand, position, reference byte, read byte) to count.
    pairs: HashMap<(End, Strand, u32, u8, u8), u64>,
    lengths: BTreeMap<(char, u32), u64>,
    edit_distances: BTreeSet<u32>,
}

impl Tally {
    fn pair(&self, end: End, strand: Strand, position: u32, reference: u8, read: u8) -> u64 {
        self.pairs
            .get(&(end, strand, position, reference, read))
            .copied()
            .unwrap_or(0)
    }

    /// Columns whose reference byte is `base`, whatever the read has.
    fn reference(&self, end: End, strand: Strand, position: u32, base: u8) -> u64 {
        self.pairs
            .iter()
            .filter(|((e, s, p, r, _), _)| (*e, *s, *p, *r) == (end, strand, position, base))
            .map(|(_, n)| n)
            .sum()
    }

    /// Columns whose read byte is `base`, whatever the reference has.
    fn read(&self, end: End, strand: Strand, position: u32, base: u8) -> u64 {
        self.pairs
            .iter()
            .filter(|((e, s, p, _, r), _)| (*e, *s, *p, *r) == (end, strand, position, base))
            .map(|(_, n)| n)
            .sum()
    }
}

impl EventSink for Tally {
    fn column(&mut self, column: &Column) {
        let strand = self.strand.expect("strand is set before the walk");
        for (end, position) in [(End::Five, column.pos5), (End::Three, column.pos3)] {
            if position < WINDOW {
                *self
                    .pairs
                    .entry((end, strand, position, column.reference, column.read))
                    .or_default() += 1;
            }
        }
    }

    fn read(&mut self, summary: &ReadSummary) {
        let strand = if summary.strand == Strand::Forward {
            '+'
        } else {
            '-'
        };
        *self.lengths.entry((strand, summary.length)).or_default() += 1;
        self.edit_distances.insert(summary.edit_distance);
    }
}

fn tally(sam: &str, fasta: &str, keep: impl Fn(&Record) -> bool) -> Tally {
    let fixtures = common::repository().join("tests/fixtures");
    let sam = common::read_sam(&fixtures.join(sam));
    let sequences = common::read_fasta(&fixtures.join(fasta));
    let mut tally = Tally::default();
    for record in sam.records.iter().filter(|r| keep(r)) {
        let name = &sam.references[record.reference_id.expect("reference") as usize];
        let bases = common::aligned_reference(record, &sequences[name]);
        tally.strand = Some(record.strand());
        Dp11View
            .walk(record, &AlignedReference::new(&bases), &mut tally)
            .expect("fixture record");
    }
    tally
}

fn table(case: &str, file: &str) -> Vec<Vec<String>> {
    let path = common::repository()
        .join("tests/golden/damageprofiler")
        .join(case)
        .join("expected")
        .join(file);
    fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("{}: {e}", path.display()))
        .lines()
        .filter(|line| !line.starts_with('#'))
        .skip(1) // column names
        .map(|line| line.split('\t').map(str::to_owned).collect())
        .collect()
}

/// A count printed by Java's `Double.toString`, such as `12.0`.
fn count(text: &str) -> u64 {
    let value: f64 = text
        .parse()
        .unwrap_or_else(|_| panic!("not a number: {text}"));
    assert_eq!(value.fract(), 0.0, "{text}");
    value as u64
}

fn block(row: &[String]) -> (End, Strand, u32) {
    let end = match row[1].as_str() {
        "5p" => End::Five,
        "3p" => End::Three,
        other => panic!("end {other}"),
    };
    let strand = if row[2] == "+" {
        Strand::Forward
    } else {
        Strand::Reverse
    };
    (end, strand, row[3].parse::<u32>().expect("position") - 1)
}

fn check_misincorporation(case: &str, tally: &Tally) {
    let rows = table(case, "misincorporation.txt");
    assert_eq!(rows.len(), 4 * WINDOW as usize, "{case}: rows");
    // Reference base, read base, in the column order of the file.
    const SUBSTITUTIONS: [(u8, u8); 12] = [
        (b'G', b'A'),
        (b'C', b'T'),
        (b'A', b'G'),
        (b'T', b'C'),
        (b'A', b'C'),
        (b'A', b'T'),
        (b'C', b'G'),
        (b'C', b'A'),
        (b'T', b'G'),
        (b'T', b'A'),
        (b'G', b'C'),
        (b'G', b'T'),
    ];
    for mut row in rows {
        if row.len() == 29 {
            // Known defect of 1.1: no tab between G>T and A>- in three of the four
            // blocks, so two counts run together as in "0.00.0".
            let joined = row.remove(20);
            let split = joined.find(".0").expect("two counts") + 2;
            row.insert(20, joined[..split].to_owned());
            row.insert(21, joined[split..].to_owned());
        }
        assert_eq!(row.len(), 30, "{case}: {row:?}");
        let (end, strand, position) = block(&row);
        let at = format!("{case} {end:?} {strand:?} position {}", position + 1);

        let composition: Vec<u64> = b"ACGT"
            .iter()
            .map(|&b| tally.reference(end, strand, position, b))
            .collect();
        for (i, base) in "ACGT".chars().enumerate() {
            assert_eq!(composition[i], count(&row[4 + i]), "{at}: reference {base}");
        }
        assert_eq!(
            composition.iter().sum::<u64>(),
            count(&row[8]),
            "{at}: Total"
        );
        for (i, (reference, read)) in SUBSTITUTIONS.into_iter().enumerate() {
            assert_eq!(
                tally.pair(end, strand, position, reference, read),
                count(&row[9 + i]),
                "{at}: {}>{}",
                reference as char,
                read as char
            );
        }
        // A>- T>- C>- G>-: a reference base facing a gap, which this view never reports.
        for (i, reference) in b"ATCG".iter().enumerate() {
            assert_eq!(
                tally.pair(end, strand, position, *reference, b'-'),
                count(&row[21 + i]),
                "{at}: deletion"
            );
        }
        // ->A ->T ->C ->G. The Java code files a gap facing a gap under ->T and never
        // counts an inserted T, so that column is compared with a count that is always 0.
        for (i, read) in b"A-CG".iter().copied().enumerate() {
            assert_eq!(
                tally.pair(end, strand, position, b'-', read),
                count(&row[25 + i]),
                "{at}: insertion"
            );
        }
        assert_eq!(count(&row[29]), 0, "{at}: S");
    }
}

fn check_sample_composition(case: &str, tally: &Tally) {
    let rows = table(case, "DNA_composition_sample.txt");
    assert_eq!(rows.len(), 4 * WINDOW as usize, "{case}: rows");
    for row in rows {
        let (end, strand, position) = block(&row);
        let composition: Vec<u64> = b"ACGT"
            .iter()
            .map(|&b| tally.read(end, strand, position, b))
            .collect();
        let expected: Vec<u64> = row[4..8]
            .iter()
            .map(|n| n.parse().expect("count"))
            .collect();
        assert_eq!(
            composition,
            expected,
            "{case} {end:?} {strand:?} position {}",
            position + 1
        );
        assert_eq!(
            composition.iter().sum::<u64>(),
            row[8].parse::<u64>().expect("total")
        );
    }
}

fn check_lengths(case: &str, tally: &Tally) {
    let expected: BTreeMap<(char, u32), u64> = table(case, "lgdistribution.txt")
        .into_iter()
        .map(|row| {
            (
                (row[0].chars().next().unwrap(), row[1].parse().unwrap()),
                row[2].parse().unwrap(),
            )
        })
        .collect();
    assert_eq!(tally.lengths, expected, "{case}: lengths");
}

fn check_edit_distances(case: &str, tally: &Tally) {
    let expected: BTreeSet<u32> = table(case, "editDistance.txt")
        .into_iter()
        .map(|row| count(&row[0]) as u32)
        .collect();
    assert_eq!(tally.edit_distances, expected, "{case}: edit distances");
}

fn check(case: &str, sam: &str, fasta: &str, keep: impl Fn(&Record) -> bool) {
    assert!(
        Path::new(
            &common::repository()
                .join("tests/golden/damageprofiler")
                .join(case)
        )
        .is_dir(),
        "no golden case {case}"
    );
    let tally = tally(sam, fasta, keep);
    assert!(!tally.lengths.is_empty(), "{case}: no reads");
    check_misincorporation(case, &tally);
    check_sample_composition(case, &tally);
    check_lengths(case, &tally);
    check_edit_distances(case, &tally);
}

/// The only filter of the Java tool: the unmapped flag.
fn mapped(record: &Record) -> bool {
    !record.flags.is_unmapped()
}

#[test]
fn basic() {
    check("basic", "basic.sam", "ref1.fa", mapped);
}

#[test]
fn soft_clips() {
    check("softclip", "softclip.sam", "ref1.fa", mapped);
}

#[test]
fn insertions_and_deletions() {
    check("indels", "indels.sam", "ref1.fa", mapped);
}

#[test]
fn every_flag_but_unmapped_is_used() {
    check("flags", "flags.sam", "ref1.fa", mapped);
}

#[test]
fn only_merged_reads() {
    check("only-merged", "merged_names.sam", "ref1.fa", |r| {
        mapped(r) && r.name.starts_with(b"M_")
    });
}

#[test]
fn two_references() {
    check("two-refs-default", "two_refs.sam", "two_refs.fa", mapped);
}

#[test]
fn other_reference_names() {
    check("chrT-md", "basic_chrT.sam", "chrT.fa", mapped);
    check("gi-name-md-and-reference", "gi.sam", "gi.fa", mapped);
}
