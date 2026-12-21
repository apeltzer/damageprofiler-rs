//! The two reads of a pair that were not merged, as the two ends of the
//! fragment they come from (PLAN.md, OP-09).
//!
//! A read of a pair is sequenced from one end of the fragment inward, so only
//! its 5' end is an end of the molecule; its 3' end is where the sequencing
//! stopped, unless the fragment is shorter than the read. The first read of
//! the pair starts at the fragment's 5' end. The last read starts at the 5'
//! end of the other strand, which is the fragment's 3' end: what it shows at
//! its 5' end, complemented, is what a merged read of the fragment shows at
//! its 3' end. So with [`Pairs::Fragments`]
//!
//! * the first read is counted from its 5' end only, on its own strand;
//! * the last read is counted from its 5' end only, as the 3' end of the
//!   fragment: complemented, on the strand of the fragment, which is the other
//!   strand, and with the reference bases before its 5' end as those after the
//!   fragment's 3' end;
//! * the length of the fragment is the template length of the pair, `TLEN`,
//!   if the pair is properly aligned, and it is counted once, with the first
//!   read.
//!
//! Each read is looked at by itself, so the two reads of a pair need not come
//! one after the other, nor both be counted: a read whose mate was left out
//! still gives its end of the fragment.

use crate::counts::Symbol;
use crate::record::{Flags, Record, Strand};
use crate::view::{Column, EventSink, ReadSummary, complement};

/// How `profile` counts the reads of pairs that were not merged.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Pairs {
    /// Each read of a pair gives one end of its fragment, and the pair the
    /// fragment's length.
    #[default]
    Fragments,
    /// Each read is a molecule of its own, with both ends and its own length,
    /// as DamageProfiler 1.1 counts every read.
    Reads,
}

impl Pairs {
    /// The name in the summary file and on the command line.
    pub const fn name(self) -> &'static str {
        match self {
            Self::Fragments => "fragments",
            Self::Reads => "reads",
        }
    }

    /// The rule of a name, as [`Pairs::name`] gives it.
    pub fn from_name(name: &str) -> Option<Self> {
        [Self::Fragments, Self::Reads]
            .into_iter()
            .find(|pairs| pairs.name() == name)
    }

    /// What `record` is to its fragment under this rule.
    pub const fn mate(self, record: &Record) -> Mate {
        if matches!(self, Self::Reads) || !record.flags.is_paired() {
            return Mate::Single;
        }
        match (
            record.flags.has(Flags::FIRST),
            record.flags.has(Flags::LAST),
        ) {
            (true, false) => Mate::First,
            (false, true) => Mate::Last,
            // Neither or both: the record does not say which end it is.
            _ => Mate::Single,
        }
    }
}

/// What a read is to the fragment it comes from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mate {
    /// A read that is a whole molecule: a single-end read, a merged pair, or
    /// any read with [`Pairs::Reads`].
    Single,
    /// The first read of a pair: the fragment's 5' end.
    First,
    /// The last read of a pair: the fragment's 3' end.
    Last,
}

impl Mate {
    /// The strand of the fragment the read is counted on.
    pub fn strand(self, record: &Record) -> Strand {
        let strand = record.strand();
        match self {
            Self::Single | Self::First => strand,
            Self::Last => strand.opposite(),
        }
    }
}

/// The length of the fragment of a read of a pair: the absolute template
/// length, if the pair is properly aligned and the length is not 0. `None`
/// otherwise, and for a read that is not of a pair.
pub fn fragment_length(record: &Record) -> Option<u32> {
    if !record.flags.is_paired() || !record.flags.has(Flags::PROPER_PAIR) {
        return None;
    }
    match u32::try_from(record.template_length.unsigned_abs()) {
        Ok(0) | Err(_) => None,
        Ok(length) => Some(length),
    }
}

/// A distance from an end that no counter looks at.
const NOWHERE: u32 = u32::MAX;

/// A sink that hands on the columns of one read of a pair as one end of its
/// fragment, and its summary with the length of the fragment, if it is the
/// first read and the length is known, and no length otherwise. A read that
/// is a molecule, [`Mate::Single`], is handed on as it is.
///
/// It also takes `matches` off the edit distance: the matches at masked
/// positions, which a walk over a masked reference counts as mismatches
/// ([`crate::mask`]).
pub struct FragmentEnd<S> {
    /// Where the columns go.
    pub sink: S,
    /// Which read of the pair it is, or [`Mate::Single`].
    pub mate: Mate,
    /// The length of the fragment, for the first read.
    pub length: Option<u32>,
    /// Matches at masked positions, which are not part of the edit distance.
    pub matches: u32,
}

impl<S: EventSink> EventSink for FragmentEnd<S> {
    // Always in line, as the tally's own: left to the compiler, it was called
    // for every column, and a run on 2.9 million reads of pairs took 13 %
    // longer than one that counted them as molecules.
    #[inline(always)]
    fn column(&mut self, column: &Column) {
        match self.mate {
            Mate::Single => self.sink.column(column),
            Mate::First => self.sink.column(&Column {
                pos3: NOWHERE,
                ..*column
            }),
            Mate::Last => self.sink.column(&Column {
                strand: column.strand.opposite(),
                pos5: NOWHERE,
                pos3: column.pos5,
                reference: complement(column.reference),
                read: complement(column.read),
                ..*column
            }),
        }
    }

    #[inline]
    fn read(&mut self, summary: &ReadSummary) {
        let (strand, length) = match self.mate {
            Mate::Single => (summary.strand, summary.length),
            Mate::First => (summary.strand, self.length),
            Mate::Last => (summary.strand.opposite(), None),
        };
        self.sink.read(&ReadSummary {
            strand,
            length,
            edit_distance: summary.edit_distance.saturating_sub(self.matches),
            ..*summary
        });
    }

    #[inline]
    fn window(&self) -> Option<u32> {
        self.sink.window()
    }
}

/// The reference bases next to the fragment's ends that a read of a pair
/// gives, from those next to its own ends as [`crate::view::flanks`] gives
/// them: the first read those before its 5' end, the last read those before
/// its 5' end, complemented, as those after the fragment's 3' end.
pub fn fragment_flanks(mate: Mate, five: &mut Vec<Symbol>, three: &mut Vec<Symbol>) {
    match mate {
        Mate::Single => {}
        Mate::First => three.clear(),
        Mate::Last => {
            std::mem::swap(five, three);
            five.clear();
            for symbol in three.iter_mut() {
                *symbol = symbol.complement();
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::view::{ColumnKind, Context};

    fn record(flags: u16, template_length: i64) -> Record {
        Record {
            flags: Flags(flags),
            template_length,
            ..Record::default()
        }
    }

    #[test]
    fn the_flags_say_which_end_a_read_is() {
        let first = Flags::PAIRED | Flags::FIRST;
        let last = Flags::PAIRED | Flags::LAST;
        for (flags, mate) in [
            (0, Mate::Single),
            (Flags::FIRST, Mate::Single),
            (first, Mate::First),
            (last, Mate::Last),
            (last | Flags::REVERSE, Mate::Last),
            (Flags::PAIRED, Mate::Single),
            (first | Flags::LAST, Mate::Single),
        ] {
            assert_eq!(Pairs::Fragments.mate(&record(flags, 0)), mate, "{flags:#x}");
            assert_eq!(Pairs::Reads.mate(&record(flags, 0)), Mate::Single);
        }
        let reverse_last = record(last | Flags::REVERSE, 0);
        assert_eq!(Mate::Last.strand(&reverse_last), Strand::Forward);
        assert_eq!(Mate::First.strand(&reverse_last), Strand::Reverse);
    }

    #[test]
    fn a_proper_pair_gives_its_template_length() {
        let proper = Flags::PAIRED | Flags::PROPER_PAIR;
        assert_eq!(fragment_length(&record(proper, 85)), Some(85));
        assert_eq!(fragment_length(&record(proper, -85)), Some(85));
        assert_eq!(fragment_length(&record(proper, 0)), None);
        assert_eq!(fragment_length(&record(Flags::PAIRED, 85)), None);
        assert_eq!(fragment_length(&record(Flags::PROPER_PAIR, 85)), None);
        assert_eq!(fragment_length(&record(proper, i64::MIN)), None);
    }

    #[derive(Default)]
    struct Seen {
        columns: Vec<Column>,
        reads: Vec<ReadSummary>,
    }

    impl EventSink for Seen {
        fn column(&mut self, column: &Column) {
            self.columns.push(*column);
        }
        fn read(&mut self, summary: &ReadSummary) {
            self.reads.push(*summary);
        }
    }

    fn column(pos5: u32, pos3: u32) -> Column {
        Column {
            strand: Strand::Reverse,
            kind: ColumnKind::Aligned,
            pos5,
            pos3,
            reference: b'C',
            read: b'T',
            quality: Some(30),
            context: Context::CpG,
        }
    }

    fn summary() -> ReadSummary {
        ReadSummary {
            strand: Strand::Reverse,
            length: Some(40),
            edit_distance: 1,
            aligned: 40,
            inserted: 0,
            deleted: 0,
            soft_clipped: 0,
            hard_clipped: 0,
            reference_span: 40,
        }
    }

    #[test]
    fn the_last_read_is_the_fragments_3_end_complemented_on_the_other_strand() {
        let mut first = FragmentEnd {
            sink: Seen::default(),
            mate: Mate::First,
            length: Some(85),
            matches: 0,
        };
        first.column(&column(2, 37));
        first.read(&summary());
        assert_eq!(
            first.sink.columns,
            [Column {
                pos3: NOWHERE,
                ..column(2, 37)
            }]
        );
        assert_eq!(first.sink.reads[0].length, Some(85));
        assert_eq!(first.sink.reads[0].strand, Strand::Reverse);

        let mut last = FragmentEnd {
            sink: Seen::default(),
            mate: Mate::Last,
            length: Some(85),
            matches: 0,
        };
        last.column(&column(2, 37));
        last.read(&summary());
        let seen = last.sink.columns[0];
        assert_eq!((seen.pos5, seen.pos3), (NOWHERE, 2));
        assert_eq!((seen.reference, seen.read), (b'G', b'A'));
        assert_eq!((seen.strand, seen.context), (Strand::Forward, Context::CpG));
        assert_eq!(last.sink.reads[0].length, None);
        assert_eq!(last.sink.reads[0].strand, Strand::Forward);
        assert_eq!(last.sink.reads[0].edit_distance, 1);
    }

    #[test]
    fn the_last_read_gives_the_bases_after_the_fragment() {
        let (mut five, mut three) = (vec![Symbol::A, Symbol::C], vec![Symbol::G]);
        fragment_flanks(Mate::Last, &mut five, &mut three);
        assert_eq!((five, three), (vec![], vec![Symbol::T, Symbol::G]));
        let (mut five, mut three) = (vec![Symbol::A], vec![Symbol::G]);
        fragment_flanks(Mate::First, &mut five, &mut three);
        assert_eq!((five, three), (vec![Symbol::A], vec![]));
    }
}
