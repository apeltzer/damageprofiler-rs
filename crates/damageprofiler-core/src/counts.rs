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

    /// The symbol of the complementary base: `A` and `T`, `C` and `G` swap,
    /// and the others stay what they are.
    pub const fn complement(self) -> Self {
        match self {
            Self::A => Self::T,
            Self::C => Self::G,
            Self::G => Self::C,
            Self::T => Self::A,
            other => other,
        }
    }

    /// Classifies a character exactly: only uppercase `A`, `C`, `G`, `T` are
    /// bases. DamageProfiler 1.1 counts this way; the native view folds case
    /// before it reports a column, so the same rule serves both.
    #[inline]
    pub const fn of(byte: u8) -> Self {
        Self::OF[byte as usize]
    }

    /// The symbol of every byte. A table and not a `match`, because which
    /// base comes next cannot be foreseen: a branch on it is guessed wrong
    /// every other time, and this is asked twice for every column.
    const OF: [Self; 256] = {
        let mut of = [Self::Other; 256];
        of[b'A' as usize] = Self::A;
        of[b'C' as usize] = Self::C;
        of[b'G' as usize] = Self::G;
        of[b'T' as usize] = Self::T;
        of[b'-' as usize] = Self::Gap;
        of
    };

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

/// Number of cells of a tensor with this window.
const fn cells_of(window: u32) -> usize {
    4 * window as usize * CELLS
}

/// Index of the first cell of a position, if it is inside the window.
#[inline]
fn base_of(window: u32, end: End, strand: Strand, position: u32) -> Option<usize> {
    (position < window).then(|| {
        let block = (end as usize) * 2 + (strand as usize);
        (block * window as usize + position as usize) * CELLS
    })
}

/// Where the context-specific count of a pair lives, if it has one.
#[inline]
const fn context_cell(reference: Symbol, read: Symbol, context: Context) -> Option<usize> {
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

/// For a reference symbol in a context: the context-specific cell of the
/// pair with read symbol `A`, or [`NO_CONTEXT`]. The cells of the other read
/// symbols follow two apart.
const CONTEXT_CELL_OF_A: [[u8; 4]; SYMBOLS] = {
    let contexts = [
        Context::None,
        Context::CpG,
        Context::NonCpG,
        Context::Unknown,
    ];
    let mut cells = [[NO_CONTEXT; 4]; SYMBOLS];
    let mut reference = 0;
    while reference < SYMBOLS {
        let mut context = 0;
        while context < contexts.len() {
            let of = contexts[context];
            if let Some(cell) = context_cell(Symbol::ALL[reference], Symbol::A, of) {
                cells[reference][of as usize] = cell as u8;
            }
            context += 1;
        }
        reference += 1;
    }
    cells
};

const NO_CONTEXT: u8 = u8::MAX;

/// The two cells of a column, counted from the first cell of its position,
/// and what to add to the second: the cell of the pair, and its
/// context-specific cell with 1, or the cell of the pair once more with 0.
///
/// The same as [`context_cell`] says, without a branch: whether a reference
/// base is a C or G in a known context changes from column to column.
#[inline]
fn cells_of_column(reference: Symbol, read: Symbol, context: Context) -> (usize, usize, bool) {
    let pair = reference as usize * SYMBOLS + read as usize;
    let of_a = CONTEXT_CELL_OF_A[reference as usize][context as usize];
    let has = of_a != NO_CONTEXT;
    let in_context = if has {
        of_a as usize + read as usize * 2
    } else {
        pair
    };
    (pair, in_context, has)
}

/// Somewhere to count columns: [`Counts`], or for one of many groups of reads
/// [`SparseCounts`] while few reads have gone in and [`Counts16`] after that.
pub trait Cells {
    /// Number of positions counted from each end.
    fn window(&self) -> u32;

    /// Counts one column at one end. Positions outside the window are ignored.
    fn add(
        &mut self,
        end: End,
        strand: Strand,
        position: u32,
        reference: Symbol,
        read: Symbol,
        context: Context,
    );
}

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
            cells: vec![0; cells_of(window)],
        }
    }

    /// Number of positions counted from each end.
    pub const fn window(&self) -> u32 {
        self.window
    }

    #[inline]
    fn base(&self, end: End, strand: Strand, position: u32) -> Option<usize> {
        base_of(self.window, end, strand, position)
    }

    /// Where the context-specific count of a pair lives, if it has one.
    #[inline]
    fn context_cell(reference: Symbol, read: Symbol, context: Context) -> Option<usize> {
        context_cell(reference, read, context)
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
        let (pair, in_context, has) = cells_of_column(reference, read, context);
        self.cells[base + pair] += 1;
        self.cells[base + in_context] += u64::from(has);
    }

    /// Counts `n` alike columns at one end, as [`Counts::add`] counts one.
    /// Positions outside the window are ignored.
    #[allow(clippy::too_many_arguments)]
    pub fn add_n(
        &mut self,
        end: End,
        strand: Strand,
        position: u32,
        reference: Symbol,
        read: Symbol,
        context: Context,
        n: u64,
    ) {
        let Some(base) = self.base(end, strand, position) else {
            return;
        };
        let (pair, in_context, has) = cells_of_column(reference, read, context);
        self.cells[base + pair] += n;
        self.cells[base + in_context] += if has { n } else { 0 };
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

impl Cells for Counts {
    #[inline]
    fn window(&self) -> u32 {
        self.window
    }

    #[inline]
    fn add(
        &mut self,
        end: End,
        strand: Strand,
        position: u32,
        reference: Symbol,
        read: Symbol,
        context: Context,
    ) {
        Self::add(self, end, strand, position, reference, read, context);
    }
}

impl Counts {
    /// Roughly the bytes the counts take.
    pub const fn bytes(&self) -> usize {
        self.cells.capacity() * size_of::<u64>()
    }
}

/// The counts of a tensor in 16 bits a cell: a quarter of the room of
/// [`Counts`], for the many groups of reads that have outgrown a
/// [`SparseCounts`] and will never count a cell past 65,535.
///
/// A count that does not fit is not lost: it is noted on the side, and
/// [`Counts16::is_crowded`] says after the read that it is time for
/// [`Counts16::to_dense`].
#[derive(Clone, Debug)]
pub struct Counts16 {
    window: u32,
    cells: Vec<u16>,
    /// The index of a cell, once for each count that did not fit.
    spilled: Vec<u32>,
}

impl Counts16 {
    /// An empty tensor for the first `window` positions from each end.
    ///
    /// # Panics
    ///
    /// If the cells of such a window cannot be numbered with 32 bits.
    pub fn new(window: u32) -> Self {
        assert!(
            u32::try_from(cells_of(window)).is_ok(),
            "a window of {window} positions is too large"
        );
        Self {
            window,
            cells: vec![0; cells_of(window)],
            spilled: Vec::new(),
        }
    }

    /// Number of positions counted from each end.
    pub const fn window(&self) -> u32 {
        self.window
    }

    /// Roughly the bytes the counts take.
    pub const fn bytes(&self) -> usize {
        self.cells.capacity() * size_of::<u16>() + self.spilled.capacity() * size_of::<u32>()
    }

    /// Whether a count has outgrown its 16 bits.
    pub const fn is_crowded(&self) -> bool {
        !self.spilled.is_empty()
    }

    /// Adds 1 or 0 to a cell.
    #[inline]
    fn bump(&mut self, index: usize, by: bool) {
        let cell = &mut self.cells[index];
        match cell.checked_add(u16::from(by)) {
            Some(more) => *cell = more,
            None => self.spill(index),
        }
    }

    /// Notes a count that did not fit. Kept out of the way of [`Self::bump`]:
    /// with this in line, counting a column was not put in line into the walk
    /// over a read, and the call cost more than the count
    /// (`docs/decisions/0007-speed.md`, step 5).
    #[cold]
    #[inline(never)]
    fn spill(&mut self, index: usize) {
        self.spilled.push(index as u32);
    }

    /// The same counts as a tensor of 64-bit numbers.
    pub fn to_dense(&self) -> Counts {
        let mut dense = Counts::new(self.window);
        self.add_to(&mut dense);
        dense
    }

    /// Adds these counts to a tensor.
    ///
    /// # Panics
    ///
    /// If the windows differ.
    pub fn add_to(&self, dense: &mut Counts) {
        assert_eq!(
            self.window, dense.window,
            "count tensors with different windows"
        );
        for (sum, &count) in dense.cells.iter_mut().zip(&self.cells) {
            *sum += u64::from(count);
        }
        for &index in &self.spilled {
            dense.cells[index as usize] += 1;
        }
    }

    /// Adds the counts of `other`, if every sum fits 16 bits. Otherwise
    /// nothing changes and the answer is `false`: the sum then belongs into a
    /// [`Counts`].
    ///
    /// # Panics
    ///
    /// If the windows differ.
    pub fn merge(&mut self, other: &Self) -> bool {
        assert_eq!(
            self.window, other.window,
            "count tensors with different windows"
        );
        let fits = !self.is_crowded()
            && !other.is_crowded()
            && self
                .cells
                .iter()
                .zip(&other.cells)
                .all(|(mine, theirs)| mine.checked_add(*theirs).is_some());
        if fits {
            for (mine, theirs) in self.cells.iter_mut().zip(&other.cells) {
                *mine += theirs;
            }
        }
        fits
    }

    /// Adds the counts of a list, if every sum fits 16 bits. Otherwise
    /// nothing changes and the answer is `false`.
    ///
    /// # Panics
    ///
    /// If the windows differ.
    pub fn take(&mut self, list: &SparseCounts) -> bool {
        assert_eq!(
            self.window, list.window,
            "count tensors with different windows"
        );
        let cells = list.cells();
        let sum = |mine: u16, count: u64| u16::try_from(u64::from(mine) + count).ok();
        let fits = !self.is_crowded()
            && cells
                .iter()
                .all(|&(index, count)| sum(self.cells[index as usize], count).is_some());
        if fits {
            for (index, count) in cells {
                let cell = &mut self.cells[index as usize];
                *cell = sum(*cell, count).expect("checked above");
            }
        }
        fits
    }
}

impl Cells for Counts16 {
    #[inline]
    fn window(&self) -> u32 {
        self.window
    }

    #[inline]
    fn add(
        &mut self,
        end: End,
        strand: Strand,
        position: u32,
        reference: Symbol,
        read: Symbol,
        context: Context,
    ) {
        let Some(base) = base_of(self.window, end, strand, position) else {
            return;
        };
        let (pair, in_context, has) = cells_of_column(reference, read, context);
        self.bump(base + pair, true);
        self.bump(base + in_context, has);
    }
}

/// Two tensors are equal when they hold the same counts, noted on the side
/// or not.
impl PartialEq for Counts16 {
    fn eq(&self, other: &Self) -> bool {
        self.to_dense() == other.to_dense()
    }
}

impl Eq for Counts16 {}

/// A list stops being worth it when more than one cell in this many is in
/// use: with room for the cells to come it then takes a third of what
/// [`Counts16`] takes, and finding a cell in it costs several times what it
/// costs there. Real reads fill a tensor slowly: of the 6,000 cells of a
/// window of 25 positions, 35 reads of a library used about 500 and 500 reads
/// about 900 when this was measured.
const SPARSE_SHARE: usize = 8;

/// A list of up to this many entries is not put in order at all: the handful
/// of reads of a very small group are only written down. With a million
/// groups of three reads each, half that many entries cost a third more time,
/// because most groups were then sorted once for nothing.
const LOG: usize = 512;

/// The list grows by this many entries at a time while it is not in order.
const STEP: usize = 64;

/// Fewest new cells that are collected at the end of a list in order before
/// they are put in their places.
const TAIL: usize = 32;

/// The fewest bits an entry of the list keeps for its count.
const LEAST_COUNT_BITS: u32 = 8;

/// The counts of a tensor that few reads went into, as a list of the cells in
/// use.
///
/// A read touches a few dozen cells, and [`Counts`] has thousands, so for one
/// of very many groups of reads, most of them small, this is far smaller. It
/// counts the same columns into the same cells. Whoever fills one asks
/// [`SparseCounts::is_crowded`] after each read and moves on to
/// [`SparseCounts::to_dense`] when the answer is yes.
///
/// A cell and its count share 32 bits. The first columns are only written
/// down, one entry each. When that has become a few hundred entries, they are
/// put in order, one entry per cell. From then on a cell that is in the list
/// is found by halving and counted up where it is; a cell that is not is put
/// at the end, and the end is sorted into the list when enough has come
/// together, so that a new cell does not move half the list each time.
#[derive(Clone, Debug)]
pub struct SparseCounts {
    window: u32,
    /// How many of the low bits of an entry hold the count; the bits above
    /// them hold the index of the cell in [`Counts`].
    count_bits: u32,
    /// The first `sorted` entries are in ascending order, one per cell. After
    /// them come entries in the order they were made in, of cells that may
    /// have an entry already.
    list: Vec<u32>,
    sorted: usize,
    /// The length at which the list is put in order again.
    limit: usize,
    /// A count has outgrown the bits of an entry. The cell then has several
    /// entries, and it is time for a [`Counts`].
    full: bool,
}

impl SparseCounts {
    /// Whether the cells of such a window can be put in a list, which they
    /// can for up to 69,905 positions.
    pub const fn fits(window: u32) -> bool {
        Self::count_bits(window) >= LEAST_COUNT_BITS
    }

    /// The bits that the number of a cell leaves of 32.
    const fn count_bits(window: u32) -> u32 {
        let cells = cells_of(window);
        let largest = if cells == 0 { 0 } else { cells - 1 };
        let index_bits = usize::BITS - largest.leading_zeros();
        32u32.saturating_sub(index_bits)
    }

    /// An empty list for the first `window` positions from each end.
    ///
    /// # Panics
    ///
    /// If the window does not [fit](Self::fits).
    pub fn new(window: u32) -> Self {
        assert!(
            Self::fits(window),
            "a window of {window} positions is too large for a list of cells"
        );
        Self {
            window,
            count_bits: Self::count_bits(window),
            list: Vec::new(),
            sorted: 0,
            limit: LOG,
            full: false,
        }
    }

    /// Number of positions counted from each end.
    pub const fn window(&self) -> u32 {
        self.window
    }

    /// Whether nothing was counted.
    pub const fn is_empty(&self) -> bool {
        self.list.is_empty()
    }

    /// Roughly the bytes the counts take.
    pub const fn bytes(&self) -> usize {
        self.list.capacity() * size_of::<u32>()
    }

    /// Whether a tensor is the better place by now: more than an eighth of
    /// the cells are in the list, or a count has outgrown its entry.
    pub const fn is_crowded(&self) -> bool {
        self.full || self.sorted > cells_of(self.window) / SPARSE_SHARE
    }

    /// The largest count of an entry.
    const fn most(&self) -> u32 {
        (1 << self.count_bits) - 1
    }

    #[inline]
    fn bump(&mut self, index: usize) {
        let first = (index as u32) << self.count_bits;
        let most = self.most();
        let sorted = &mut self.list[..self.sorted];
        let at = sorted.partition_point(|&entry| entry < first);
        if let Some(entry) = sorted.get_mut(at)
            && *entry >> self.count_bits == index as u32
        {
            if *entry & most != most {
                *entry += 1;
                return;
            }
            self.full = true;
        }
        self.append(first | 1);
    }

    fn append(&mut self, entry: u32) {
        if self.list.len() == self.list.capacity() {
            // Only a list that is not in order yet gets here: one in order
            // has its room from when it was put in order.
            let room = self.limit.saturating_sub(self.list.len()).clamp(1, STEP);
            self.list.reserve_exact(room);
        }
        self.list.push(entry);
        if self.list.len() >= self.limit {
            self.tidy();
        }
    }

    /// Sorts the entries at the end into the list, one entry per cell.
    fn tidy(&mut self) {
        let (count_bits, most) = (self.count_bits, u64::from(self.most()));
        let (old, new) = self.list.split_at_mut(self.sorted);
        new.sort_unstable();
        let mut merged: Vec<u32> = Vec::with_capacity(old.len() + new.len());
        let mut full = self.full;
        // The cell that entries are being added up for, and their sum.
        let mut current: Option<(u32, u64)> = None;
        let mut close = |cell: Option<(u32, u64)>, merged: &mut Vec<u32>| {
            let Some((index, mut count)) = cell else {
                return;
            };
            while count > most {
                merged.push(index << count_bits | most as u32);
                count -= most;
                full = true;
            }
            merged.push(index << count_bits | count as u32);
        };
        let (mut old, mut new) = (old.iter().peekable(), new.iter().peekable());
        loop {
            let entry = match (old.peek(), new.peek()) {
                (Some(&&a), Some(&&b)) if a <= b => {
                    old.next();
                    a
                }
                (Some(&&a), None) => {
                    old.next();
                    a
                }
                (_, Some(&&b)) => {
                    new.next();
                    b
                }
                (None, None) => break,
            };
            let (index, count) = (entry >> count_bits, u64::from(entry) & most);
            match &mut current {
                Some((cell, sum)) if *cell == index => *sum += count,
                _ => {
                    close(current.take(), &mut merged);
                    current = Some((index, count));
                }
            }
        }
        close(current, &mut merged);
        self.full = full;
        self.sorted = merged.len();
        self.limit = self.sorted + TAIL.max(self.sorted / 4);
        // Room for what may come until the next time, and no more.
        merged.shrink_to(self.limit);
        merged.reserve_exact(self.limit - merged.len());
        self.list = merged;
    }

    /// The same counts as a tensor with a number for every cell.
    pub fn to_dense(&self) -> Counts {
        let mut dense = Counts::new(self.window);
        self.add_to(&mut dense);
        dense
    }

    /// Adds these counts to a tensor.
    ///
    /// # Panics
    ///
    /// If the windows differ.
    pub fn add_to(&self, dense: &mut Counts) {
        assert_eq!(
            self.window, dense.window,
            "count tensors with different windows"
        );
        let most = self.most();
        for &entry in &self.list {
            dense.cells[(entry >> self.count_bits) as usize] += u64::from(entry & most);
        }
    }

    /// The same counts as a tensor of 16-bit numbers, if they fit.
    pub fn to_mid(&self) -> Option<Counts16> {
        let mut mid = Counts16::new(self.window);
        mid.take(self).then_some(mid)
    }

    /// Adds the counts of `other`. The sum may be [crowded](Self::is_crowded).
    ///
    /// # Panics
    ///
    /// If the windows differ.
    pub fn merge(&mut self, other: &Self) {
        assert_eq!(
            self.window, other.window,
            "count tensors with different windows"
        );
        self.full |= other.full;
        if !other.list.is_empty() {
            self.list.extend_from_slice(&other.list);
            self.tidy();
        }
    }

    /// The cells in use with their counts, in ascending order.
    fn cells(&self) -> Vec<(u32, u64)> {
        let most = self.most();
        let mut cells: Vec<(u32, u64)> = Vec::new();
        let mut entries = self.list.clone();
        entries.sort_unstable();
        for entry in entries {
            let (index, count) = (entry >> self.count_bits, u64::from(entry & most));
            match cells.last_mut() {
                Some((last, sum)) if *last == index => *sum += count,
                _ => cells.push((index, count)),
            }
        }
        cells
    }
}

/// Two lists are equal when they hold the same counts, in whichever order
/// their entries are at the moment.
impl PartialEq for SparseCounts {
    fn eq(&self, other: &Self) -> bool {
        self.window == other.window && self.cells() == other.cells()
    }
}

impl Eq for SparseCounts {}

impl Cells for SparseCounts {
    #[inline]
    fn window(&self) -> u32 {
        self.window
    }

    #[inline]
    fn add(
        &mut self,
        end: End,
        strand: Strand,
        position: u32,
        reference: Symbol,
        read: Symbol,
        context: Context,
    ) {
        let Some(base) = base_of(self.window, end, strand, position) else {
            return;
        };
        self.bump(base + reference as usize * SYMBOLS + read as usize);
        if let Some(cell) = context_cell(reference, read, context) {
            self.bump(base + cell);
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

    type Column = (End, Strand, u32, Symbol, Symbol, Context);

    /// Made-up columns: the same list for every tensor that is compared.
    fn columns(seed: u64, n: usize) -> Vec<Column> {
        let mut state = seed;
        let mut below = move |limit: u64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state % limit
        };
        (0..n)
            .map(|_| {
                (
                    End::BOTH[below(2) as usize],
                    [Forward, Reverse][below(2) as usize],
                    // Now and then outside the window of 10.
                    below(11) as u32,
                    Symbol::ALL[below(6) as usize],
                    Symbol::ALL[below(6) as usize],
                    [
                        Context::None,
                        Context::CpG,
                        Context::NonCpG,
                        Context::Unknown,
                    ][below(4) as usize],
                )
            })
            .collect()
    }

    fn filled<C: Cells>(mut counts: C, columns: &[Column]) -> C {
        for &(end, strand, position, reference, read, context) in columns {
            counts.add(end, strand, position, reference, read, context);
        }
        counts
    }

    #[test]
    fn a_list_counts_what_a_tensor_counts() {
        for n in [0, 1, 7, 150, 511, 512, 513, 600, 1_000, 5_000] {
            let columns = columns(0x9E37_79B9_7F4A_7C15, n);
            let dense = filled(Counts::new(10), &columns);
            let sparse = filled(SparseCounts::new(10), &columns);
            assert_eq!(sparse.to_dense(), dense, "{n} columns");
            assert_eq!(sparse.is_empty(), dense.is_empty(), "{n} columns");
            assert_eq!(sparse.window(), 10);
            assert!(!sparse.full);
            // The part that is in order has each cell once.
            let cell = |entry: &u32| entry >> sparse.count_bits;
            assert!(
                sparse.list[..sparse.sorted]
                    .windows(2)
                    .all(|pair| cell(&pair[0]) < cell(&pair[1]))
            );
            // What is not in order yet is less than it takes to sort it in,
            // and the list has no more room than that.
            assert!(sparse.list.len() < sparse.limit, "{n} columns");
            assert!(sparse.list.capacity() <= sparse.limit, "{n} columns");
            if sparse.sorted == 0 {
                assert_eq!(sparse.limit, LOG, "{n} columns");
                assert!(sparse.list.capacity() < sparse.list.len() + STEP);
            } else {
                assert_eq!(sparse.limit - sparse.sorted, TAIL.max(sparse.sorted / 4));
            }

            // Added to a tensor that holds something already.
            let before = super::tests::columns(5, 40);
            let mut sum = filled(Counts::new(10), &before);
            sparse.add_to(&mut sum);
            let both: Vec<Column> = before.iter().chain(&columns).copied().collect();
            assert_eq!(sum, filled(Counts::new(10), &both));
        }
    }

    /// Cells of pairs without a context, one after the other.
    fn pairs(window: u32) -> Vec<Column> {
        let mut pairs = Vec::new();
        for end in End::BOTH {
            for strand in [Forward, Reverse] {
                for position in 0..window {
                    for reference in [A, T, Other, Gap] {
                        for read in Symbol::ALL {
                            pairs.push((end, strand, position, reference, read, Context::None));
                        }
                    }
                }
            }
        }
        pairs
    }

    #[test]
    fn a_list_is_crowded_past_an_eighth_of_the_cells() {
        let cells = 4 * 25 * CELLS;
        let share = cells / 8;
        let pairs = pairs(25);
        assert_eq!(SparseCounts::new(25).bytes(), 0);
        // One read, a hundred columns: a few hundred bytes.
        let one = filled(SparseCounts::new(25), &pairs[..100]);
        assert!(one.bytes() <= 128 * 4, "{} bytes", one.bytes());

        let mut counts = filled(SparseCounts::new(25), &pairs[..share]);
        assert!(!counts.is_crowded());
        // Four bytes a cell and room for a quarter more: a third of the two
        // bytes of every cell, and a twelfth of the eight.
        let most = share * 4 * 5 / 4 + TAIL * 4;
        assert!(counts.bytes() <= most, "{} bytes", counts.bytes());
        assert!(counts.bytes() * 3 < Counts16::new(25).bytes());
        assert!(counts.bytes() * 12 < Counts::new(25).bytes());
        // Cells that are in the list already change nothing about that,
        // however often they are counted.
        for _ in 0..3 {
            counts = filled(counts, &pairs[..share]);
        }
        assert!(!counts.is_crowded());
        assert!(counts.bytes() <= most, "{} bytes", counts.bytes());
        // More cells do, at the latest when the new ones have been sorted in.
        let more = share + (share / 4).max(TAIL);
        counts = filled(counts, &pairs[share..more]);
        assert!(counts.is_crowded());
        let expected = filled(
            filled(Counts::new(25), &pairs[..more]),
            &pairs[..share].repeat(3),
        );
        assert_eq!(expected.get(End::Five, Forward, 0, A, A), 4);
        assert_eq!(counts.to_dense(), expected);
        assert_eq!(counts.to_mid().expect("small counts").to_dense(), expected);
    }

    #[test]
    fn a_count_that_outgrows_its_entry_is_kept_and_the_list_is_crowded() {
        // The largest window a list takes leaves eight bits for a count.
        let window = 69_905;
        assert!(SparseCounts::fits(window));
        assert!(!SparseCounts::fits(window + 1));
        assert!(!SparseCounts::fits(u32::MAX));
        let mut counts = SparseCounts::new(window);
        assert_eq!(counts.most(), 255);
        let column = (End::Three, Reverse, window - 1, T, T, Context::None);
        let other = (End::Five, Forward, 0, A, A, Context::None);
        for n in 1..=1_000u64 {
            counts = filled(counts, &[column]);
            if n % 100 == 0 {
                counts = filled(counts, &[other]);
            }
            let dense = counts.to_dense();
            assert_eq!(dense.get(End::Three, Reverse, window - 1, T, T), n);
            assert_eq!(dense.get(End::Five, Forward, 0, A, A), n / 100);
            // While the columns are only written down there is no count to
            // outgrow anything; once they are in order, 255 is the most.
            if counts.is_crowded() {
                assert!(n > 255, "{n} columns");
            }
        }
        assert!(counts.is_crowded());

        // The same when lists are added up.
        let mut sum = SparseCounts::new(window);
        for _ in 0..3 {
            sum.merge(&filled(SparseCounts::new(window), &[column; 100]));
        }
        assert!(sum.is_crowded());
        assert_eq!(
            sum.to_dense().get(End::Three, Reverse, window - 1, T, T),
            300
        );
    }

    #[test]
    #[should_panic(expected = "too large for a list of cells")]
    fn a_list_is_not_made_for_a_window_it_cannot_hold() {
        let _ = SparseCounts::new(69_906);
    }

    #[test]
    fn two_lists_become_one() {
        let (few, many) = (columns(21, 60), columns(22, 70));
        let both: Vec<Column> = few.iter().chain(&many).copied().collect();
        let mut sum = filled(SparseCounts::new(10), &few);
        sum.merge(&filled(SparseCounts::new(10), &many));
        assert_eq!(sum, filled(SparseCounts::new(10), &both));
        assert_eq!(
            sum.to_dense(),
            filled(Counts::new(10), &both),
            "the sum of two lists"
        );
        assert!(!sum.is_crowded());
        sum.merge(&SparseCounts::new(10));
        assert_eq!(sum, filled(SparseCounts::new(10), &both));
        let mut empty = SparseCounts::new(10);
        empty.merge(&sum);
        assert_eq!(empty, sum);
        assert_ne!(empty, filled(SparseCounts::new(10), &few));
        assert_ne!(empty, SparseCounts::new(10));

        // Too many cells for a list: the sum is right, and it is crowded.
        let large = columns(23, 3_000);
        sum.merge(&filled(SparseCounts::new(10), &large));
        assert!(sum.is_crowded());
        let all: Vec<Column> = both.iter().chain(&large).copied().collect();
        assert_eq!(sum.to_dense(), filled(Counts::new(10), &all));
    }

    #[test]
    fn sixteen_bits_count_what_sixty_four_count() {
        for n in [0, 1, 150, 5_000] {
            let columns = columns(0x9E37_79B9_7F4A_7C15, n);
            let dense = filled(Counts::new(10), &columns);
            let mid = filled(Counts16::new(10), &columns);
            assert_eq!(mid.to_dense(), dense, "{n} columns");
            assert_eq!(mid.window(), 10);
            assert!(!mid.is_crowded());
            assert_eq!(mid.bytes() * 4, dense.bytes());
            let mut sum = filled(Counts::new(10), &columns);
            mid.add_to(&mut sum);
            let twice: Vec<Column> = columns.iter().chain(&columns).copied().collect();
            assert_eq!(sum, filled(Counts::new(10), &twice));
            // From a list.
            let list = filled(SparseCounts::new(10), &columns);
            assert_eq!(list.to_mid().expect("small counts"), mid, "{n} columns");
        }
    }

    #[test]
    fn a_count_past_sixteen_bits_is_kept_on_the_side() {
        let column = (End::Five, Forward, 3, C, T, Context::CpG);
        let other = (End::Three, Reverse, 0, G, G, Context::None);
        let mut mid = Counts16::new(5);
        mid = filled(mid, &vec![column; 65_535]);
        mid = filled(mid, &[other]);
        assert!(!mid.is_crowded());
        let mut expected = filled(Counts::new(5), &vec![column; 65_535]);
        expected = filled(expected, &[other]);
        assert_eq!(mid.to_dense(), expected);
        // Sums that do not fit are refused, and nothing has changed.
        let before = mid.clone();
        assert!(!mid.merge(&filled(Counts16::new(5), &[column])));
        assert!(!mid.take(&filled(SparseCounts::new(5), &[column])));
        assert_eq!(mid, before);
        assert_eq!(mid.to_dense(), expected);
        // Sums that do are not.
        assert!(mid.merge(&filled(Counts16::new(5), &[other, other])));
        assert!(mid.take(&filled(SparseCounts::new(5), &[other])));
        expected = filled(expected, &[other; 3]);
        assert_eq!(mid.to_dense(), expected);

        // One more column: both of its cells are full.
        mid = filled(mid, &[column, column, column]);
        assert!(mid.is_crowded());
        assert_eq!(mid.spilled.len(), 6);
        expected = filled(expected, &[column; 3]);
        assert_eq!(mid.to_dense(), expected);
        assert_eq!(expected.get(End::Five, Forward, 3, C, T), 65_538);
        assert_eq!(
            expected.get_in_context(End::Five, Forward, 3, C, T, Context::CpG),
            65_538
        );
        // Nothing is added to a tensor that has counts on the side, or from one.
        assert!(!mid.merge(&Counts16::new(5)));
        assert!(!mid.take(&SparseCounts::new(5)));
        assert!(!Counts16::new(5).merge(&mid));
        // A list with a count that 16 bits do not hold is no such tensor.
        let mut list = filled(SparseCounts::new(5), &vec![column; 65_535]);
        assert!(list.to_mid().is_some());
        list = filled(list, &[column]);
        assert!(list.to_mid().is_none());
        assert_eq!(list.to_dense().get(End::Five, Forward, 3, C, T), 65_536);
    }

    #[test]
    #[should_panic(expected = "different windows")]
    fn lists_of_different_windows_are_not_added() {
        SparseCounts::new(4).add_to(&mut Counts::new(5));
    }

    #[test]
    fn many_alike_columns_are_counted_as_one_after_another() {
        let contexts = [
            Context::None,
            Context::CpG,
            Context::NonCpG,
            Context::Unknown,
        ];
        let mut one_by_one = Counts::new(3);
        let mut at_once = Counts::new(3);
        let mut n = 0;
        for end in End::BOTH {
            for strand in [Strand::Forward, Strand::Reverse] {
                for position in 0..4 {
                    for reference in Symbol::ALL {
                        for read in Symbol::ALL {
                            for context in contexts {
                                n = (n + 7) % 5;
                                for _ in 0..n {
                                    one_by_one.add(end, strand, position, reference, read, context);
                                }
                                at_once.add_n(end, strand, position, reference, read, context, n);
                            }
                        }
                    }
                }
            }
        }
        assert!(!at_once.is_empty());
        assert_eq!(at_once, one_by_one);
    }
}
