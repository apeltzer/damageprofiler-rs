//! The kind of library the reads come from: whether it was built from both
//! strands of the molecules or from one, and whether it was treated with
//! uracil-DNA glycosylase (UDG), which removes most of the damage.
//!
//! Neither changes what is counted. They say which of the counts show the
//! damage of the library, for the summary file and the report: the
//! substitution at each end, and the contexts of the reference bases that
//! keep their damage after the treatment.
//!
//! * Deamination turns C into U, which is read as T. At the 5' end it shows
//!   as `C>T` in every library. At the 3' end a double-stranded library shows
//!   it as `G>A`, on the strand that was filled in opposite the damaged one,
//!   and a single-stranded library as `C>T`, as it was on the molecule.
//! * UDG removes the U, but not the T that a methylated C becomes, and
//!   methylated Cs are those followed by a G. After full treatment only Cs in
//!   CpG context keep their damage; after UDG-half the first and the last base
//!   of a molecule keep theirs as well, in any context.
//!
//! These are the rules of PMDtools 0.60 for `--CpG` and `--UDGhalf`.

use crate::counts::{Counts, End, Symbol};
use crate::record::Strand;
use crate::view::Context;

/// Which strands of the molecules a library was built from.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Strandedness {
    /// Both: damage shows as `C>T` at the 5' end and `G>A` at the 3' end.
    #[default]
    Double,
    /// One: damage shows as `C>T` at both ends.
    Single,
}

impl Strandedness {
    /// The name in the summary file and on the command line.
    pub const fn name(self) -> &'static str {
        match self {
            Self::Double => "ds",
            Self::Single => "ss",
        }
    }

    /// The strandedness of a name of [`Strandedness::name`].
    pub fn from_name(name: &str) -> Option<Self> {
        [Self::Double, Self::Single]
            .into_iter()
            .find(|strandedness| strandedness.name() == name)
    }
}

/// How a library was treated with uracil-DNA glycosylase.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Treatment {
    /// Not treated: every C keeps its damage.
    #[default]
    None,
    /// UDG-half: Cs in CpG context and the first and last base of the
    /// molecule keep their damage.
    Half,
    /// Full UDG: only Cs in CpG context keep their damage.
    Full,
}

impl Treatment {
    /// The name in the summary file and on the command line.
    pub const fn name(self) -> &'static str {
        match self {
            Self::None => "none",
            Self::Half => "half",
            Self::Full => "full",
        }
    }

    /// The treatment of a name of [`Treatment::name`].
    pub fn from_name(name: &str) -> Option<Self> {
        [Self::None, Self::Half, Self::Full]
            .into_iter()
            .find(|treatment| treatment.name() == name)
    }
}

/// The kind of library: strandedness and treatment. The default, a
/// double-stranded library without UDG, is what DamageProfiler and mapDamage
/// assume.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct Library {
    /// Which strands the library was built from.
    pub strandedness: Strandedness,
    /// How it was treated with UDG.
    pub treatment: Treatment,
}

impl Library {
    /// The substitution that shows damage at `end`, as reference base and read
    /// base on the strand of the molecule.
    pub const fn substitution(self, end: End) -> (Symbol, Symbol) {
        match (end, self.strandedness) {
            (End::Three, Strandedness::Double) => (Symbol::G, Symbol::A),
            _ => (Symbol::C, Symbol::T),
        }
    }

    /// Whether every reference base at `position` (from 0) keeps its damage
    /// after the treatment, whatever its context. Where not, only those in
    /// CpG context do; a base whose context is not known is then not counted.
    pub const fn every_context(self, position: u32) -> bool {
        match self.treatment {
            Treatment::None => true,
            Treatment::Half => position == 0,
            Treatment::Full => false,
        }
    }

    /// How often the reference base of [`Library::substitution`] that keeps
    /// its damage was under an `A`, `C`, `G` or `T` of the read at `position`
    /// of `end`, both strands together, and how often under the damaged base.
    pub fn counted(self, counts: &Counts, end: End, position: u32) -> (u64, u64) {
        let (reference, damaged) = self.substitution(end);
        let every = self.every_context(position);
        let mut covered = 0;
        let mut changed = 0;
        for strand in [Strand::Forward, Strand::Reverse] {
            for read in Symbol::BASES {
                let count = if every {
                    counts.get(end, strand, position, reference, read)
                } else {
                    counts.get_in_context(end, strand, position, reference, read, Context::CpG)
                };
                covered += count;
                if read == damaged {
                    changed += count;
                }
            }
        }
        (covered, changed)
    }

    /// The share of the reference bases of [`Library::counted`] that the read
    /// shows damaged, or `None` where there was none.
    pub fn frequency(self, counts: &Counts, end: End, position: u32) -> Option<f64> {
        let (covered, changed) = self.counted(counts, end, position);
        // Counts stay far below 2^53, so both conversions are exact.
        (covered > 0).then_some(changed as f64 / covered as f64)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use Strand::{Forward, Reverse};
    use Symbol::{A, C, G, T};

    const ALL: [Library; 6] = {
        let mut all = [Library {
            strandedness: Strandedness::Double,
            treatment: Treatment::None,
        }; 6];
        let mut i = 0;
        while i < 6 {
            all[i].strandedness = if i < 3 {
                Strandedness::Double
            } else {
                Strandedness::Single
            };
            all[i].treatment = match i % 3 {
                0 => Treatment::None,
                1 => Treatment::Half,
                _ => Treatment::Full,
            };
            i += 1;
        }
        all
    };

    #[test]
    fn names_go_both_ways() {
        for library in ALL {
            assert_eq!(
                Strandedness::from_name(library.strandedness.name()),
                Some(library.strandedness)
            );
            assert_eq!(
                Treatment::from_name(library.treatment.name()),
                Some(library.treatment)
            );
        }
        assert_eq!(Strandedness::from_name("single"), None);
        assert_eq!(Treatment::from_name("None"), None);
        assert_eq!(Library::default(), ALL[0]);
    }

    #[test]
    fn the_three_prime_end_depends_on_the_strands() {
        for library in ALL {
            assert_eq!(library.substitution(End::Five), (C, T));
            let three = match library.strandedness {
                Strandedness::Double => (G, A),
                Strandedness::Single => (C, T),
            };
            assert_eq!(library.substitution(End::Three), three);
        }
    }

    /// Counts at positions 0 and 1 of both ends: for C and G, in each of the
    /// three contexts, a different number of bases under each read base, so
    /// that every sum can be told apart.
    fn counts() -> Counts {
        let mut counts = Counts::new(2);
        let contexts = [Context::CpG, Context::NonCpG, Context::Unknown];
        for end in [End::Five, End::Three] {
            for (s, strand) in [Forward, Reverse].into_iter().enumerate() {
                for position in 0..2 {
                    for (c, &context) in contexts.iter().enumerate() {
                        for reference in [C, G] {
                            for (r, read) in Symbol::BASES.into_iter().enumerate() {
                                let n = 1 + r as u64 + 10 * c as u64 + 100 * s as u64;
                                for _ in 0..n {
                                    counts.add(end, strand, position, reference, read, context);
                                }
                            }
                        }
                    }
                    // A deletion is not under a base of the read.
                    counts.add(end, strand, position, C, Symbol::Gap, Context::CpG);
                    counts.add(end, strand, position, G, Symbol::Gap, Context::CpG);
                }
            }
        }
        counts
    }

    #[test]
    fn the_treatment_chooses_the_contexts() {
        let counts = counts();
        // Under each read base A, C, G, T: 1, 2, 3, 4 on the forward strand,
        // 101 to 104 on the reverse, plus 10 in non-CpG and 20 in unknown context.
        let cpg = (1 + 2 + 3 + 4) + (101 + 102 + 103 + 104);
        let all = cpg * 3 + 8 * 10 + 8 * 20;
        let damaged_cpg = 4 + 104; // under T
        let damaged_all = damaged_cpg * 3 + 2 * 10 + 2 * 20;
        let damaged_cpg_ga = 1 + 101; // under A
        let damaged_all_ga = damaged_cpg_ga * 3 + 2 * 10 + 2 * 20;
        for library in ALL {
            for end in [End::Five, End::Three] {
                let ga = end == End::Three && library.strandedness == Strandedness::Double;
                let (cpg_hit, all_hit) = if ga {
                    (damaged_cpg_ga, damaged_all_ga)
                } else {
                    (damaged_cpg, damaged_all)
                };
                for position in 0..2 {
                    let every = match library.treatment {
                        Treatment::None => true,
                        Treatment::Half => position == 0,
                        Treatment::Full => false,
                    };
                    let expected = if every {
                        (all, all_hit)
                    } else {
                        (cpg, cpg_hit)
                    };
                    assert_eq!(
                        library.counted(&counts, end, position),
                        expected,
                        "{library:?} {end:?} {position}"
                    );
                    assert_eq!(
                        library.frequency(&counts, end, position),
                        Some(expected.1 as f64 / expected.0 as f64)
                    );
                }
            }
        }
    }

    #[test]
    fn no_base_is_no_frequency() {
        let mut counts = Counts::new(3);
        // Only Cs outside CpG context, at position 1.
        counts.add(End::Five, Forward, 1, C, T, Context::NonCpG);
        let none = Library::default();
        let half = Library {
            treatment: Treatment::Half,
            ..none
        };
        assert_eq!(none.frequency(&counts, End::Five, 1), Some(1.0));
        assert_eq!(half.frequency(&counts, End::Five, 1), None);
        assert_eq!(none.frequency(&counts, End::Five, 0), None);
        // Outside the window.
        assert_eq!(none.frequency(&counts, End::Five, 3), None);
    }
}
