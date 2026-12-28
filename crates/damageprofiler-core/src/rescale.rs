//! Lower base qualities for bases that may be damage, as mapDamage does with
//! `--rescale`.
//!
//! A `T` where the reference has a `C`, or an `A` where it has a `G`, is
//! either a base of the sample or damage. [`fit`](crate::briggs) tells how
//! likely damage is at each position; here that probability `p` goes into the
//! base quality, which says how likely the base is wrong. With `e` the error
//! probability of the quality, the new one is `1 - (1 - e) * (1 - p)`. See
//! `docs/decisions/0035-rescale.md`.

use std::num::NonZero;
use std::sync::atomic::{AtomicBool, Ordering};

use crate::briggs::predict::Correction;
use crate::grouping::ALL;
use crate::pairs::{Mate, Pairs};
use crate::pass::{self, Batch, PassError, Skipped};
use crate::pool::{Counter, Stop, Threads};
use crate::record::{CigarKind, Flags, Record};
use crate::reference::ReferenceProvider;
use crate::resolve::{Origin, ReferenceResolver};
use crate::sink::{AlignmentWriter, WholeRecord};
use crate::source::{Header, RawRecords, RecordSource};
use crate::view::{
    AlignedReference, AlignmentView, Column, ColumnKind, EventSink, NativeView, ReadSummary,
    WalkError,
};

/// The name of the tag for the sum of the probabilities, as mapDamage has it.
pub const TAG: [u8; 2] = *b"MR";

/// No table goes further from an end than this.
const MOST_POSITIONS: usize = 10_000;

/// How likely a substitution is damage, by its distance from the ends.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Probabilities {
    five: Vec<Correction>,
    three: Vec<Correction>,
}

/// What is wrong with a table of probabilities.
#[derive(Clone, Debug, PartialEq, Eq, thiserror::Error)]
pub enum TableError {
    /// The first line is that of neither kind of table.
    #[error(
        "neither correction.tsv of `fit --mcmc` nor Stats_out_MCMC_correct_prob.csv of mapDamage: \
         the first line does not name their columns"
    )]
    Header,
    /// A line does not have what the first line says.
    #[error("line {line}: {what}")]
    Line {
        /// The number of the line, from 1.
        line: usize,
        /// What is wrong with it.
        what: &'static str,
    },
    /// No line for all reads.
    #[error("it has no line for all reads")]
    Empty,
}

impl Probabilities {
    /// Reads `correction.tsv` as `fit --mcmc` writes it, of which the lines
    /// for all reads are taken, or `Stats_out_MCMC_correct_prob.csv` of
    /// mapDamage. The first line tells which it is.
    pub fn parse(text: &str) -> Result<Self, TableError> {
        let mut lines = text.lines().enumerate();
        let header = lines.next().map_or("", |(_, line)| line);
        let own = header.contains('\t');
        let split = |line: &str| -> Vec<String> {
            line.split(if own { '\t' } else { ',' })
                .map(|field| field.trim().trim_matches('"').to_owned())
                .collect()
        };
        let names = split(header);
        let column = |name: &str| names.iter().position(|other| other == name);
        let columns = if own {
            [column("position"), column("C>T"), column("G>A")]
        } else {
            [column("Position"), column("C.T"), column("G.A")]
        };
        let [Some(position), Some(c_to_t), Some(g_to_a)] = columns else {
            return Err(TableError::Header);
        };
        let groups = if own {
            let (Some(stratum), Some(end)) = (column("stratum"), column("end")) else {
                return Err(TableError::Header);
            };
            Some((stratum, end))
        } else {
            None
        };

        let mut five = Vec::new();
        let mut three = Vec::new();
        for (index, line) in lines {
            let wrong = |what| TableError::Line {
                line: index + 1,
                what,
            };
            if line.trim().is_empty() {
                continue;
            }
            let fields = split(line);
            if fields.len() != names.len() {
                return Err(wrong("another number of columns than the first line"));
            }
            let mut place: i64 = fields[position]
                .parse()
                .map_err(|_| wrong("the position is not a whole number"))?;
            if let Some((stratum, end)) = groups {
                if fields[stratum] != ALL {
                    continue;
                }
                match (&*fields[end], place) {
                    ("5p", 1..) => {}
                    ("3p", 1..) => place = -place,
                    _ => {
                        return Err(wrong(
                            "the end is not 5p or 3p, or the position not above 0",
                        ));
                    }
                }
            }
            let distance = place.unsigned_abs() as usize;
            if !(1..=MOST_POSITIONS).contains(&distance) {
                return Err(wrong("the position is 0 or too far from the end"));
            }
            let probability = |column: usize| {
                fields[column]
                    .parse::<f64>()
                    .ok()
                    .filter(|value| (0.0..=1.0).contains(value))
                    .ok_or_else(|| wrong("not a probability between 0 and 1"))
            };
            let row = Correction {
                c_to_t: probability(c_to_t)?,
                g_to_a: probability(g_to_a)?,
            };
            let rows: &mut Vec<Option<Correction>> = if place > 0 { &mut five } else { &mut three };
            if rows.len() < distance {
                rows.resize(distance, None);
            }
            if rows[distance - 1].replace(row).is_some() {
                return Err(wrong("the position is there twice"));
            }
        }
        if five.is_empty() && three.is_empty() {
            return Err(TableError::Empty);
        }
        // Damage is not known at a position that is not there.
        let filled = |rows: Vec<Option<Correction>>| {
            rows.into_iter().map(Option::unwrap_or_default).collect()
        };
        Ok(Self {
            five: filled(five),
            three: filled(three),
        })
    }

    /// The same for at most so many bases at each end; further inside,
    /// nothing is damage.
    #[must_use]
    pub fn within(mut self, five: Option<usize>, three: Option<usize>) -> Self {
        self.five.truncate(five.unwrap_or(usize::MAX));
        self.three.truncate(three.unwrap_or(usize::MAX));
        self
    }

    /// How many positions there are at the end that has more.
    fn reach(&self) -> usize {
        self.five.len().max(self.three.len())
    }
}

/// Which rules say where in the molecule a base is.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Rules {
    /// Those of `profile`, whose counts `fit` has the probabilities from:
    /// clipped bases belong to the molecule, and the reads of a pair are the
    /// two ends of their fragment.
    #[default]
    Native,
    /// Those of mapDamage 2.2.3: positions count from the ends of the
    /// alignment, and a read of a pair is rescaled only if the two face each
    /// other, from its 5' end.
    MapDamage,
}

/// What a run did.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Totals {
    /// Records read, all of which are written.
    pub records: u64,
    /// Bases whose quality is lower than before.
    pub lowered: u64,
    /// Reads that were not looked at, by reason, in the order of
    /// [`Skipped::ALL`].
    pub skipped: [u64; Skipped::ALL.len()],
    /// Reads whose `MD` tag gives other bases than the reference.
    pub md_differs: u64,
}

impl Totals {
    /// Reads that were looked at, and have the tag [`TAG`] now.
    pub fn rescaled(&self) -> u64 {
        self.records - self.skipped.iter().sum::<u64>()
    }

    fn add(&mut self, other: &Self) {
        self.records += other.records;
        self.lowered += other.lowered;
        for (mine, theirs) in self.skipped.iter_mut().zip(other.skipped) {
            *mine += theirs;
        }
        self.md_differs += other.md_differs;
    }
}

/// The quality of a base that is damage with this probability. The operations
/// are those of mapDamage in its order, so that the last digit and with it the
/// rounding is the same.
fn lower(quality: u8, damage: f64) -> u8 {
    if damage == 0.0 {
        return quality;
    }
    let right = 1.0 - libm::pow(10.0, -f64::from(quality) / 10.0);
    let wrong = 1.0 - (1.0 - damage) * right;
    // Python rounds a half to the even number.
    (-10.0 * libm::log10(wrong)).round_ties_even() as u8
}

/// How a read is looked at.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Ends {
    /// The nearer end of the molecule decides, the 3' end in the middle.
    Both,
    /// The read has the 5' end of its fragment only.
    Five,
    /// The 5' end of the read is the 3' end of its fragment, on the other
    /// strand.
    Last,
}

/// Collects the bases of a read that may be damage.
struct Finder<'a> {
    table: &'a Probabilities,
    ends: Ends,
    /// Bases of the molecule before the first and after the last one that
    /// count, in the orientation of the molecule.
    left_out: (u32, u32),
    window: NonZero<u32>,
    /// Distance from the 5' end of the molecule, and the probability.
    found: &'a mut Vec<(u32, f64)>,
}

impl EventSink for Finder<'_> {
    fn column(&mut self, column: &Column) {
        if column.kind != ColumnKind::Aligned {
            return;
        }
        let from_c = match (column.reference, column.read) {
            (b'C', b'T') => true,
            (b'G', b'A') => false,
            _ => return,
        };
        let pos5 = column.pos5 - self.left_out.0;
        let pos3 = column.pos3 - self.left_out.1;
        let (rows, distance, from_c) = match self.ends {
            Ends::Both if pos5 >= pos3 => (&self.table.three, pos3, from_c),
            Ends::Both | Ends::Five => (&self.table.five, pos5, from_c),
            Ends::Last => (&self.table.three, pos5, !from_c),
        };
        if let Some(row) = rows.get(distance as usize) {
            let damage = if from_c { row.c_to_t } else { row.g_to_a };
            self.found.push((column.pos5, damage));
        }
    }

    fn read(&mut self, _: &ReadSummary) {}

    fn window(&self) -> Option<u32> {
        Some(self.window.get())
    }
}

/// Bases clipped at the left and at the right end as stored: all, and those
/// that are not in the record.
pub(crate) fn clips(record: &Record) -> [(u32, u32); 2] {
    let of = |ops: &mut dyn Iterator<Item = &crate::record::CigarOp>| {
        ops.take_while(|op| {
            matches!(
                op.kind,
                CigarKind::SoftClip | CigarKind::HardClip | CigarKind::Pad
            )
        })
        .fold((0, 0), |(all, hard), op| match op.kind {
            CigarKind::SoftClip => (all + op.len, hard),
            CigarKind::HardClip => (all + op.len, hard + op.len),
            _ => (all, hard),
        })
    };
    [
        of(&mut record.cigar.iter()),
        of(&mut record.cigar.iter().rev()),
    ]
}

/// Which end of its molecule a read shows by the rules of mapDamage, or
/// `None` if it does not rescale the read.
fn ends_of_mapdamage(record: &Record) -> Option<Ends> {
    if !record.flags.is_paired() {
        return Some(Ends::Both);
    }
    let reverse = record.flags.is_reverse();
    let mate_reverse = record.flags.has(Flags::MATE_REVERSE);
    // A place that is not known is -1 for pysam.
    let (own, mate) = (record.position, record.mate_position);
    let facing = if reverse { mate < own } else { mate > own };
    (reverse != mate_reverse && facing && record.reference_id == record.mate_reference_id)
        .then_some(Ends::Five)
}

/// Lowers the qualities of `record`. Gives how many are lower now, and the
/// sum of the probabilities for the tag.
fn rescale_read(
    record: &mut Record,
    reference: &AlignedReference<'_>,
    table: &Probabilities,
    ends: Ends,
    rules: Rules,
    found: &mut Vec<(u32, f64)>,
) -> Result<(u64, f64), WalkError> {
    found.clear();
    let reverse = record.flags.is_reverse();
    let [left, right] = clips(record);
    let (first, last) = if reverse {
        (right, left)
    } else {
        (left, right)
    };
    let left_out = match rules {
        Rules::Native => (0, 0),
        Rules::MapDamage => (first.0, last.0),
    };
    let window = table.reach() as u32 + left_out.0.max(left_out.1);
    if let Some(window) = NonZero::new(window) {
        let mut finder = Finder {
            table,
            ends,
            left_out,
            window,
            found: &mut *found,
        };
        NativeView.walk(record, reference, &mut finder)?;
    }
    if reverse {
        // Added up from the 5' end on, as mapDamage does.
        found.reverse();
    }
    let mut lowered = 0;
    let mut sum = 0.0;
    let bases = record.qualities.len();
    for &(pos5, damage) in &*found {
        let place = (pos5 - first.1) as usize;
        let place = if reverse { bases - 1 - place } else { place };
        let quality = &mut record.qualities[place];
        let new = lower(*quality, damage);
        lowered += u64::from(new < *quality);
        *quality = new;
        sum += 1.0 - (1.0 - damage);
    }
    Ok((lowered, sum))
}

struct RescaleCounter<'a> {
    table: &'a Probabilities,
    rules: Rules,
    resolver: ReferenceResolver<'a>,
    /// Set when nothing more can be written.
    stop: &'a AtomicBool,
    totals: Totals,
    found: Vec<(u32, f64)>,
}

impl RescaleCounter<'_> {
    fn rescale(&mut self, whole: &mut WholeRecord) -> Result<Result<(), Skipped>, PassError> {
        let record = &mut whole.record;
        let (reference, origin) = match pass::bases_under(&mut self.resolver, record)? {
            Ok(found) => found,
            Err(reason) => return Ok(Err(reason)),
        };
        let ends = match self.rules {
            Rules::Native => Some(match Pairs::Fragments.mate(record) {
                Mate::Single => Ends::Both,
                Mate::First => Ends::Five,
                Mate::Last => Ends::Last,
            }),
            Rules::MapDamage => ends_of_mapdamage(record),
        };
        let Some(ends) = ends else {
            return Ok(Err(Skipped::Pair));
        };
        if whole.tags.has(TAG) {
            return Err(PassError::Rescaled(record.to_string()));
        }
        if origin == (Origin::ReferenceOverMd { differs: true }) {
            self.totals.md_differs += 1;
        }
        let done = rescale_read(
            record,
            &reference,
            self.table,
            ends,
            self.rules,
            &mut self.found,
        );
        let (lowered, sum) = done.map_err(|source| PassError::Record {
            read: record.to_string(),
            source,
        })?;
        self.totals.lowered += lowered;
        // Five decimals, as mapDamage has them.
        let sum: f64 = format!("{sum:.5}").parse().expect("a number");
        whole.tags.set_float(TAG, sum as f32);
        Ok(Ok(()))
    }
}

impl Counter for RescaleCounter<'_> {
    type Ordered = Batch;
    type Error = PassError;

    fn count(&mut self, _: &Record, _: &mut Batch) -> Result<(), PassError> {
        unreachable!("every record is taken whole")
    }

    fn take<R: RawRecords>(
        &mut self,
        raw: &R,
        index: usize,
        _: &mut Record,
        batch: &mut Batch,
    ) -> Result<(), Stop<PassError>> {
        if self.stop.load(Ordering::Relaxed) {
            return Err(Stop::Count(PassError::Stopped));
        }
        let mut whole = WholeRecord::default();
        raw.whole(index, &mut whole).map_err(Stop::Read)?;
        self.totals.records += 1;
        if let Err(reason) = self.rescale(&mut whole).map_err(Stop::Count)? {
            self.totals.skipped[reason as usize] += 1;
        }
        batch.reads.push(whole);
        Ok(())
    }
}

/// Writes the reads of `source` to `reads`, with the qualities of bases that
/// may be damage lowered by `table`, and finishes it.
///
/// The optional fields of the reads have to be kept
/// ([`AlignmentFile::keep_tags`](crate::source::AlignmentFile::keep_tags)).
pub fn rescale<S: RecordSource + ?Sized>(
    source: &mut S,
    reference: Option<&dyn ReferenceProvider>,
    table: &Probabilities,
    rules: Rules,
    threads: Threads,
    reads: AlignmentWriter,
) -> Result<Totals, PassError> {
    let header: Header = source.header().clone();
    let stop = AtomicBool::new(false);
    let counters = pass::run(source, threads, Some(reads), None, &stop, || {
        RescaleCounter {
            table,
            rules,
            resolver: ReferenceResolver::new(&header, reference),
            stop: &stop,
            totals: Totals::default(),
            found: Vec::new(),
        }
    })?;
    let mut totals = Totals::default();
    for counter in &counters {
        totals.add(&counter.totals);
    }
    Ok(totals)
}

#[cfg(test)]
mod tests {
    use std::io;

    use super::*;
    use crate::sink::Format;
    use crate::source::{AlignmentFile, BatchSize};

    const OWN: &str = "stratum\tend\tposition\tC>T\tG>A\n";

    #[test]
    fn both_layouts_of_the_table_are_read() {
        let row = |c_to_t, g_to_a| Correction { c_to_t, g_to_a };
        let expected = Probabilities {
            five: vec![row(0.5, 0.25), row(0.0, 0.0), row(1.0, 0.0)],
            three: vec![row(0.125, 0.75)],
        };
        // In any order, and a position that is missing is without damage.
        let own = "library=a\t5p\t1\tx\ty\nall\t3p\t1\t0.125\t0.75\nall\t5p\t3\t1\t0\n\nall\t5p\t1\t0.5\t0.25\n";
        assert_eq!(
            Probabilities::parse(&format!("{OWN}{own}")),
            Ok(expected.clone())
        );
        let theirs = "\"\",\"Position\",\"C.T\",\"G.A\"\r\n\"1\",1,0.5,2.5e-1\r\n\"2\",3,1,0\r\n\"3\",-1,0.125,0.75\r\n";
        assert_eq!(Probabilities::parse(theirs), Ok(expected.clone()));
        let within = expected.clone().within(Some(1), Some(0));
        assert_eq!((within.five.len(), within.three.len()), (1, 0));
        assert_eq!(within.five, expected.five[..1]);
        assert_eq!(expected.clone().within(None, Some(9)), expected);
    }

    #[test]
    fn a_table_that_is_none_is_an_error() {
        for (text, message) in [
            ("", "neither"),
            ("position\tC>T\tG>A\n1\t0\t0\n", "neither"),
            ("Position,C.T\n1,0\n", "neither"),
            (OWN, "no line for all reads"),
            ("Position,C.T,G.A\n1,0.5\n", "line 2: another number"),
            (
                "Position,C.T,G.A\n1,0,0\none,0,0\n",
                "line 3: the position is not",
            ),
            ("Position,C.T,G.A\n0,0,0\n", "line 2: the position is 0"),
            (
                "Position,C.T,G.A\n-10001,0,0\n",
                "line 2: the position is 0 or too far",
            ),
            ("Position,C.T,G.A\n1,1.01,0\n", "line 2: not a probability"),
            ("Position,C.T,G.A\n1,0,-0.1\n", "line 2: not a probability"),
            ("Position,C.T,G.A\n1,0,NaN\n", "line 2: not a probability"),
            (
                "Position,C.T,G.A\n1,0,0\n1,0,0\n",
                "line 3: the position is there twice",
            ),
        ] {
            let error = Probabilities::parse(text).expect_err(text).to_string();
            assert!(error.contains(message), "{text}: {error}");
        }
        for line in ["all\t4p\t1\t0\t0", "all\t5p\t-1\t0\t0", "all\t3p\t0\t0\t0"] {
            let error = Probabilities::parse(&format!("{OWN}{line}\n"));
            assert!(error.is_err_and(|error| error.to_string().contains("the end is not")));
        }
    }

    /// The run ends soon after, with the reason, and not at the end of a
    /// large input.
    #[test]
    fn reads_that_cannot_be_written_end_the_run() {
        struct Full;
        impl io::Write for Full {
            fn write(&mut self, _: &[u8]) -> io::Result<usize> {
                Err(io::Error::other("no space left"))
            }

            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/fixtures/simulated.sam"
        );
        let mut input = AlignmentFile::open(path).expect("the fixture");
        let header = input.header_text();
        let output = io::BufWriter::with_capacity(1000, Full);
        let writer = AlignmentWriter::new(Box::new(output), Format::Sam, &header, None, 0);
        let threads = Threads::ONE.with_batch(BatchSize::of_records(10));
        let error = rescale(
            &mut input,
            None,
            &Probabilities::default(),
            Rules::Native,
            threads,
            writer.expect("nothing is written yet"),
        )
        .expect_err("the disk is full");
        assert!(error.to_string().contains("no space left"), "{error}");
        let left = input.read_record(&mut Record::default());
        assert!(left.expect("a record"), "the input is not read to its end");
    }

    #[test]
    fn a_quality_falls_with_the_probability_of_damage() {
        assert_eq!(lower(40, 0.0), 40);
        // Too high for its error to be told from 0.
        assert_eq!(lower(200, 0.0), 200);
        // The error is 0.1 + 0.9 * 0.0001.
        assert_eq!(lower(40, 0.1), 10);
        assert_eq!(lower(40, 1.0), 0);
        assert_eq!(lower(0, 0.5), 0);
        // Whatever the quality, damage at 0.5 leaves no more than 3.
        assert_eq!(lower(255, 0.5), 3);
        for quality in 0..=93 {
            assert_eq!(lower(quality, 0.0), quality);
            // So small a probability changes nothing, and is worked out.
            assert_eq!(lower(quality, 1e-13), quality);
            assert!(lower(quality, 0.3) <= quality);
        }
    }
}
