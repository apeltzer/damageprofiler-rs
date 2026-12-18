//! The count tensor: what was seen opposite what, where.
//!
//! One [`Counts`] holds, for each end of the molecule, each strand and each
//! position within the window, how often every reference symbol faced every
//! read symbol. All counters are integers, so two tensors merge by addition and
//! the result does not depend on how the reads were split between threads.
//!
//! Every table of the original tools is a projection of this tensor: a
//! substitution column is one cell, reference composition is a sum over the read
//! symbols, read composition a sum over the reference symbols.

use crate::record::Strand;
use crate::view::Context;

/// The class of a reference or read character.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Symbol {
    /// `A`
    A,
    /// `C`
    C,
    /// `G`
    G,
    /// `T`
    T,
    /// Anything else that stands for a base or the lack of one: `N`, an ambiguity
    /// code, a lowercase letter, the `0` opposite a soft-clipped base.
    Other,
    /// `-`: the gap opposite an inserted or a deleted base.
    Gap,
}

impl Symbol {
    /// All symbols, in the order of their index.
    pub const ALL: [Self; 6] = [Self::A, Self::C, Self::G, Self::T, Self::Other, Self::Gap];
    /// The four bases.
    pub const BASES: [Self; 4] = [Self::A, Self::C, Self::G, Self::T];

    /// Classifies a character exactly: only uppercase `A`, `C`, `G`, `T` are
    /// bases. DamageProfiler 1.1 counts this way; the native view folds case
    /// before it reports a column, so the same rule serves both.
    #[inline]
    pub const fn of(byte: u8) -> Self {
        match byte {
            b'A' => Self::A,
            b'C' => Self::C,
            b'G' => Self::G,
            b'T' => Self::T,
            b'-' => Self::Gap,
            _ => Self::Other,
        }
    }

    /// The character the symbol is written as; `N` for [`Symbol::Other`].
    pub const fn to_char(self) -> char {
        match self {
            Self::A => 'A',
            Self::C => 'C',
            Self::G => 'G',
            Self::T => 'T',
            Self::Other => 'N',
            Self::Gap => '-',
        }
    }
}

/// An end of the sequenced molecule.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum End {
    /// The 5' end.
    Five,
    /// The 3' end.
    Three,
}

impl End {
    /// Both ends.
    pub const BOTH: [Self; 2] = [Self::Five, Self::Three];
}

const SYMBOLS: usize = 6;
const PAIRS: usize = SYMBOLS * SYMBOLS;
/// After the 36 pairs: for reference C and G, each read symbol in CpG and in
/// non-CpG context. What is in neither is of unknown context.
const CONTEXT_CELLS: usize = 2 * SYMBOLS * 2;
const CELLS: usize = PAIRS + CONTEXT_CELLS;

/// Counts of reference symbol against read symbol by end, strand and position.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Counts {
    window: u32,
    cells: Vec<u64>,
}

impl Counts {
    /// An empty tensor for the first `window` positions from each end.
    pub fn new(window: u32) -> Self {
        Self {
            window,
            cells: vec![0; 4 * window as usize * CELLS],
        }
    }

    /// Number of positions counted from each end.
    pub const fn window(&self) -> u32 {
        self.window
    }

    #[inline]
    fn base(&self, end: End, strand: Strand, position: u32) -> Option<usize> {
        (position < self.window).then(|| {
            let block = (end as usize) * 2 + (strand as usize);
            (block * self.window as usize + position as usize) * CELLS
        })
    }

    /// Where the context-specific count of a pair lives, if it has one.
    #[inline]
    fn context_cell(reference: Symbol, read: Symbol, context: Context) -> Option<usize> {
        let reference = match reference {
            Symbol::C => 0,
            Symbol::G => 1,
            _ => return None,
        };
        let context = match context {
            Context::CpG => 0,
            Context::NonCpG => 1,
            Context::None | Context::Unknown => return None,
        };
        Some(PAIRS + (reference * SYMBOLS + read as usize) * 2 + context)
    }

    /// Counts one column at one end. Positions outside the window are ignored.
    #[inline]
    pub fn add(
        &mut self,
        end: End,
        strand: Strand,
        position: u32,
        reference: Symbol,
        read: Symbol,
        context: Context,
    ) {
        let Some(base) = self.base(end, strand, position) else {
            return;
        };
        self.cells[base + reference as usize * SYMBOLS + read as usize] += 1;
        if let Some(cell) = Self::context_cell(reference, read, context) {
            self.cells[base + cell] += 1;
        }
    }

    /// How often `reference` faced `read` at this position, in any context.
    /// Zero outside the window.
    pub fn get(
        &self,
        end: End,
        strand: Strand,
        position: u32,
        reference: Symbol,
        read: Symbol,
    ) -> u64 {
        self.base(end, strand, position).map_or(0, |base| {
            self.cells[base + reference as usize * SYMBOLS + read as usize]
        })
    }

    /// How often `reference` faced `read` at this position in one context.
    ///
    /// Only a reference `C` or `G` has a context. Columns that were reported
    /// without one count as [`Context::Unknown`]; for other reference symbols
    /// everything is in [`Context::None`].
    pub fn get_in_context(
        &self,
        end: End,
        strand: Strand,
        position: u32,
        reference: Symbol,
        read: Symbol,
        context: Context,
    ) -> u64 {
        let Some(base) = self.base(end, strand, position) else {
            return 0;
        };
        let all = self.cells[base + reference as usize * SYMBOLS + read as usize];
        let has_context = matches!(reference, Symbol::C | Symbol::G);
        let known = |context| {
            Self::context_cell(reference, read, context).map_or(0, |cell| self.cells[base + cell])
        };
        match context {
            Context::CpG | Context::NonCpG => known(context),
            Context::Unknown if has_context => all - known(Context::CpG) - known(Context::NonCpG),
            Context::None if !has_context => all,
            Context::Unknown | Context::None => 0,
        }
    }

    /// How often `reference` was seen at this position, whatever the read had.
    pub fn reference_total(
        &self,
        end: End,
        strand: Strand,
        position: u32,
        reference: Symbol,
    ) -> u64 {
        Symbol::ALL
            .iter()
            .map(|&read| self.get(end, strand, position, reference, read))
            .sum()
    }

    /// How often the read had `read` at this position, whatever the reference had.
    pub fn read_total(&self, end: End, strand: Strand, position: u32, read: Symbol) -> u64 {
        Symbol::ALL
            .iter()
            .map(|&reference| self.get(end, strand, position, reference, read))
            .sum()
    }

    /// Whether nothing was counted.
    pub fn is_empty(&self) -> bool {
        self.cells.iter().all(|&count| count == 0)
    }

    /// Adds the counts of `other`.
    ///
    /// # Panics
    ///
    /// If the two tensors have different windows; they then do not describe the
    /// same positions, and adding them would be a programming error.
    pub fn merge(&mut self, other: &Self) {
        assert_eq!(
            self.window, other.window,
            "count tensors with different windows"
        );
        for (mine, theirs) in self.cells.iter_mut().zip(&other.cells) {
            *mine += theirs;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use Strand::{Forward, Reverse};
    use Symbol::{A, C, G, Gap, Other, T};

    #[test]
    fn characters_are_classified_exactly() {
        assert_eq!(b"ACGT-".map(Symbol::of), [A, C, G, T, Gap]);
        for other in *b"Nnacgt0RY.*= " {
            assert_eq!(Symbol::of(other), Other, "{}", other as char);
        }
        for symbol in Symbol::ALL {
            let written = symbol.to_char() as u8;
            assert_eq!(Symbol::of(written), symbol);
        }
    }

    #[test]
    fn a_count_lands_in_its_own_cell() {
        let mut counts = Counts::new(5);
        assert!(counts.is_empty());
        counts.add(End::Five, Forward, 0, C, T, Context::None);
        counts.add(End::Five, Forward, 0, C, T, Context::None);
        counts.add(End::Three, Reverse, 4, G, A, Context::None);
        assert!(!counts.is_empty());
        let mut seen = 0;
        for end in End::BOTH {
            for strand in [Forward, Reverse] {
                for position in 0..5 {
                    for reference in Symbol::ALL {
                        for read in Symbol::ALL {
                            let count = counts.get(end, strand, position, reference, read);
                            let expected = match (end, strand, position, reference, read) {
                                (End::Five, Forward, 0, C, T) => 2,
                                (End::Three, Reverse, 4, G, A) => 1,
                                _ => 0,
                            };
                            assert_eq!(count, expected);
                            seen += 1;
                        }
                    }
                }
            }
        }
        assert_eq!(seen, 2 * 2 * 5 * 36);
    }

    #[test]
    fn positions_outside_the_window_are_ignored() {
        let mut counts = Counts::new(3);
        counts.add(End::Five, Forward, 3, A, A, Context::None);
        counts.add(End::Three, Reverse, u32::MAX, A, A, Context::None);
        assert!(counts.is_empty());
        assert_eq!(counts.get(End::Five, Forward, 3, A, A), 0);
        assert_eq!(counts.window(), 3);
        // A window of zero counts nothing and does not fail.
        let mut none = Counts::new(0);
        none.add(End::Five, Forward, 0, A, A, Context::None);
        assert!(none.is_empty());
    }

    #[test]
    fn composition_is_a_sum_over_the_other_symbol() {
        let mut counts = Counts::new(2);
        for (reference, read) in [
            (C, C),
            (C, C),
            (C, T),
            (C, Other),
            (Gap, C),
            (Other, C),
            (G, A),
        ] {
            counts.add(End::Five, Forward, 1, reference, read, Context::None);
        }
        let reference = |symbol| counts.reference_total(End::Five, Forward, 1, symbol);
        let read = |symbol| counts.read_total(End::Five, Forward, 1, symbol);
        assert_eq!(Symbol::ALL.map(reference), [0, 4, 1, 0, 1, 1]);
        assert_eq!(Symbol::ALL.map(read), [1, 4, 0, 1, 1, 0]);
        assert_eq!(counts.reference_total(End::Five, Forward, 0, C), 0);
        assert_eq!(counts.reference_total(End::Five, Reverse, 1, C), 0);
    }

    #[test]
    fn context_splits_reference_c_and_g_only() {
        let mut counts = Counts::new(1);
        let mut add = |reference, read, context| {
            counts.add(End::Five, Forward, 0, reference, read, context);
        };
        add(C, T, Context::CpG);
        add(C, T, Context::CpG);
        add(C, T, Context::NonCpG);
        add(C, T, Context::Unknown);
        add(C, T, Context::None);
        add(G, A, Context::NonCpG);
        add(A, A, Context::None);
        add(A, G, Context::CpG); // a context on A means nothing and is not kept
        let get = |reference, read, context| {
            counts.get_in_context(End::Five, Forward, 0, reference, read, context)
        };
        assert_eq!(counts.get(End::Five, Forward, 0, C, T), 5);
        assert_eq!(get(C, T, Context::CpG), 2);
        assert_eq!(get(C, T, Context::NonCpG), 1);
        assert_eq!(get(C, T, Context::Unknown), 2);
        assert_eq!(get(C, T, Context::None), 0);
        assert_eq!(get(G, A, Context::NonCpG), 1);
        assert_eq!(get(G, A, Context::CpG), 0);
        assert_eq!(get(A, A, Context::None), 1);
        assert_eq!(get(A, G, Context::None), 1);
        assert_eq!(get(A, G, Context::CpG), 0);
        assert_eq!(get(A, G, Context::Unknown), 0);
        assert_eq!(
            get(C, T, Context::CpG) + get(C, T, Context::NonCpG) + get(C, T, Context::Unknown),
            5
        );
    }

    #[test]
    fn merging_adds_cell_by_cell() {
        let mut first = Counts::new(4);
        let mut second = Counts::new(4);
        first.add(End::Five, Forward, 0, C, T, Context::CpG);
        first.add(End::Three, Reverse, 3, G, A, Context::None);
        second.add(End::Five, Forward, 0, C, T, Context::NonCpG);
        second.add(End::Five, Reverse, 2, A, A, Context::None);

        let mut one_way = first.clone();
        one_way.merge(&second);
        let mut other_way = second.clone();
        other_way.merge(&first);
        assert_eq!(one_way, other_way);
        assert_eq!(one_way.get(End::Five, Forward, 0, C, T), 2);
        assert_eq!(
            one_way.get_in_context(End::Five, Forward, 0, C, T, Context::CpG),
            1
        );
        assert_eq!(
            one_way.get_in_context(End::Five, Forward, 0, C, T, Context::NonCpG),
            1
        );
        assert_eq!(one_way.get(End::Three, Reverse, 3, G, A), 1);
        assert_eq!(one_way.get(End::Five, Reverse, 2, A, A), 1);

        let mut with_empty = first.clone();
        with_empty.merge(&Counts::new(4));
        assert_eq!(with_empty, first);
    }

    #[test]
    #[should_panic(expected = "different windows")]
    fn merging_tensors_of_different_windows_is_refused() {
        Counts::new(4).merge(&Counts::new(5));
    }
}
