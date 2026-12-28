//! The plots, as SVG and PDF.
//!
//! [`DamagePlot`] draws substitution frequencies by position from the ends of
//! the molecule: both ends side by side on one scale, the 5' end on the left
//! with position 1 at its left edge, the 3' end on the right with position 1
//! at its right edge, so that both ends of the molecule face outwards; or one
//! end alone. `C>T` and `G>A` are drawn in colour, insertions and deletions
//! if there are curves of them, and the other substitutions in grey.
//! [`Histogram`] draws a count per whole number as columns, for read lengths
//! and edit distances, in one panel or in a panel per strand.
//!
//! A plot is first a [`Drawing`], which is written as SVG or as a page of a
//! PDF file ([`pdf`]). The plots are static images. Every number in them is
//! written with two decimals at most, from additions, multiplications and
//! divisions only, so that a plot is the same file on every platform
//! (`docs/decisions/0008-determinism.md`).

pub mod chain;
mod colour;
mod drawing;
mod pdf;
pub mod predictive;
pub(crate) mod summary;

pub use colour::{Colour, ColourError};
pub use drawing::Drawing;
pub(crate) use drawing::escape;
pub use pdf::pdf;

use drawing::{Anchor, Item, Text};

/// Width and height of a plot, in pixels.
const WIDTH: f64 = 720.0;
const HEIGHT: f64 = 420.0;

/// The chart surface, inks and grid.
const SURFACE: Colour = Colour::rgb(0xff, 0xff, 0xff);
const INK: Colour = Colour::rgb(0x19, 0x19, 0x19);
const SECONDARY_INK: Colour = Colour::rgb(0x66, 0x66, 0x66);
const GRID: Colour = Colour::rgb(0xe7, 0xe7, 0xe7);
const BASELINE: Colour = Colour::rgb(0xc2, 0xc2, 0xc2);
const COLUMNS: Colour = Colour::rgb(0x25, 0x7d, 0xe0);

/// Where the plot area begins: below title and subtitle in a histogram, and
/// below the legend and the names of the ends in the damage plot.
const TOP: f64 = 84.0;
const DAMAGE_TOP: f64 = 124.0;
/// Room below it: tick labels and the axis name.
const BOTTOM: f64 = 56.0;
const RIGHT: f64 = 24.0;

/// What a curve is, for its colour, width and place in the legend.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// `C>T`, the damage of the 5' end of double-stranded libraries.
    CToT,
    /// `G>A`, the damage of their 3' end.
    GToA,
    /// Inserted bases.
    Insertions,
    /// Deleted bases.
    Deletions,
    /// Any other substitution.
    Other,
}

impl Kind {
    /// The kinds in the order of the legend.
    const ALL: [Self; 5] = [
        Self::CToT,
        Self::GToA,
        Self::Insertions,
        Self::Deletions,
        Self::Other,
    ];

    /// The name in the legend.
    fn label(self) -> &'static str {
        match self {
            Self::CToT => "C>T",
            Self::GToA => "G>A",
            Self::Insertions => "insertions",
            Self::Deletions => "deletions",
            Self::Other => "other substitutions",
        }
    }
}

/// One curve's frequency at each position, position 1 first; `None` where
/// the reference base was not covered.
#[derive(Clone, Debug, PartialEq)]
pub struct Curve {
    /// Its name, such as `C>T`.
    pub name: String,
    /// What it is drawn as.
    pub kind: Kind,
    /// The frequencies.
    pub values: Vec<Option<f64>>,
}

/// Colours of the curves of a damage plot, and whether `G>A` is drawn as
/// thick as `C>T`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Style {
    /// `C>T`.
    pub c_to_t: Colour,
    /// `G>A`.
    pub g_to_a: Colour,
    /// Insertions.
    pub insertions: Colour,
    /// Deletions.
    pub deletions: Colour,
    /// The other substitutions.
    pub other: Colour,
    /// `G>A` as thick as `C>T`. In a single-stranded library the 3' end
    /// shows `C>T` as well, and `G>A` is no damage signal.
    pub thick_g_to_a: bool,
}

impl Style {
    /// The colours of `profile`.
    pub const NATIVE: Self = Self {
        c_to_t: Colour::rgb(0xec, 0x46, 0x47),
        g_to_a: Colour::rgb(0x25, 0x7d, 0xe0),
        insertions: Colour::rgb(0xb0, 0x4f, 0xc3),
        deletions: Colour::rgb(0x2f, 0x9e, 0x6b),
        other: Colour::rgb(0xc8, 0xc8, 0xc8),
        thick_g_to_a: true,
    };

    /// The colours of DamageProfiler 1.1, which `legacy` draws unless its
    /// colour options say otherwise: red, blue, magenta, green and grey.
    pub const DAMAGEPROFILER: Self = Self {
        c_to_t: Colour::rgb(255, 0, 0),
        g_to_a: Colour::rgb(0, 0, 255),
        insertions: Colour::rgb(255, 0, 255),
        deletions: Colour::rgb(0, 128, 0),
        other: Colour::rgb(128, 128, 128),
        thick_g_to_a: true,
    };

    /// Colour and line width of a kind of curve.
    fn of(self, kind: Kind) -> (Colour, f64) {
        match kind {
            Kind::CToT => (self.c_to_t, 2.0),
            Kind::GToA => (self.g_to_a, if self.thick_g_to_a { 2.0 } else { 1.0 }),
            Kind::Insertions => (self.insertions, 1.5),
            Kind::Deletions => (self.deletions, 1.5),
            Kind::Other => (self.other, 1.0),
        }
    }
}

/// Which ends a damage plot shows.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Ends {
    /// Both, side by side on one scale.
    Both,
    /// The 5' end alone.
    Five,
    /// The 3' end alone.
    Three,
}

/// Substitution frequencies by position from the ends of the molecule.
#[derive(Clone, Debug, PartialEq)]
pub struct DamagePlot {
    /// The title, such as the name of the input.
    pub title: String,
    /// The line under it, such as the number of reads.
    pub subtitle: String,
    /// Positions shown from each end; curves with more values are cut.
    pub positions: usize,
    /// The top of the frequency axis; chosen from the data if `None`, from
    /// the curves of both ends even if only one is drawn, so that the plots
    /// of either end have one scale.
    pub top: Option<f64>,
    /// Which ends are drawn.
    pub ends: Ends,
    /// Colours of the curves.
    pub style: Style,
    /// The curves at the 5' end.
    pub five_prime: Vec<Curve>,
    /// The curves at the 3' end, position 1 being the last base.
    pub three_prime: Vec<Curve>,
}

/// The counts of one panel of a histogram.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Panel {
    /// Its name above it, such as `+ strand`; none for a single panel.
    pub name: Option<String>,
    /// `[value, count]` pairs, smallest value first.
    pub bins: Vec<(u32, u64)>,
}

/// A count for each whole number, drawn as columns, in panels one above the
/// other on the same scales.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Histogram {
    /// The title, such as the name of the input.
    pub title: String,
    /// The line under it; "{what} of N reads" if `None`.
    pub subtitle: Option<String>,
    /// What is counted: "Molecule lengths".
    pub what: String,
    /// The name of the horizontal axis.
    pub axis: String,
    /// The panels, at least one.
    pub panels: Vec<Panel>,
}

/// The share of `part` in `whole` in percent with one decimal, from whole
/// numbers, half rounded up: `57.3`.
pub(crate) fn percent(part: u64, whole: u64) -> String {
    let tenths = (u128::from(part) * 1000 + u128::from(whole) / 2) / u128::from(whole);
    format!("{}.{}", tenths / 10, tenths % 10)
}

/// A whole number with a comma between thousands: `12,345`.
pub fn grouped(value: u64) -> String {
    let digits = value.to_string();
    let mut out = String::new();
    for (index, digit) in digits.chars().enumerate() {
        if index > 0 && (digits.len() - index).is_multiple_of(3) {
            out.push(',');
        }
        out.push(digit);
    }
    out
}

/// `10^exponent` as a whole number.
fn power_of_ten(exponent: u32) -> u64 {
    (0..exponent).fold(1, |power, _| power * 10)
}

/// A distance between ticks: 1, 2 or 5 times a power of ten.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Step {
    mantissa: u64,
    exponent: i32,
}

impl Step {
    /// The steps from small to large.
    fn all() -> impl Iterator<Item = Self> {
        (-6..=18).flat_map(|exponent| {
            [1, 2, 5]
                .into_iter()
                .map(move |mantissa| Self { mantissa, exponent })
        })
    }

    /// `k` steps, as a number.
    fn times(self, k: u64) -> f64 {
        let units = k * self.mantissa;
        if self.exponent >= 0 {
            (units * power_of_ten(self.exponent.unsigned_abs())) as f64
        } else {
            units as f64 / power_of_ten(self.exponent.unsigned_abs()) as f64
        }
    }

    /// The smallest step for which `top` is at most `most` steps away from 0.
    /// A quotient a hair above a whole number, as 0.05 / 0.01 can give, counts
    /// as that number.
    fn for_top(top: f64, most: u64) -> Self {
        Self::all()
            .find(|step| top / step.times(1) <= most as f64 * (1.0 + 1e-9))
            .unwrap_or(Self {
                mantissa: 5,
                exponent: 18,
            })
    }

    /// How `k` steps are labelled. Decimals as many as the step needs;
    /// whole numbers with commas, or as `12.5K`, `3M` once `compact`.
    fn label(self, k: u64, compact: bool) -> String {
        let units = k * self.mantissa;
        if self.exponent < 0 {
            let places = self.exponent.unsigned_abs() as usize;
            let digits = format!("{units:0>width$}", width = places + 1);
            let (whole, fraction) = digits.split_at(digits.len() - places);
            return format!("{whole}.{fraction}");
        }
        let value = units * power_of_ten(self.exponent.unsigned_abs());
        if !compact || value < 1_000 {
            return grouped(value);
        }
        let (unit, suffix) = [(1_000_000_000, "B"), (1_000_000, "M"), (1_000, "K")]
            .into_iter()
            .find(|&(unit, _)| value >= unit)
            .expect("value is at least 1,000");
        let whole = value / unit;
        let tenths = value % unit / (unit / 10);
        if value.is_multiple_of(unit / 10) && tenths != 0 {
            format!("{whole}.{tenths}{suffix}")
        } else if value.is_multiple_of(unit) {
            format!("{whole}{suffix}")
        } else {
            grouped(value)
        }
    }
}

/// The value axis: ticks from 0 up to its top.
#[derive(Clone, Debug, PartialEq)]
struct Axis {
    top: f64,
    ticks: Vec<(f64, String)>,
}

impl Axis {
    /// An axis for values up to `largest`, with a top on a tick, or with the
    /// given `top`. `fallback` is the top when nothing is above 0.
    fn new(largest: f64, top: Option<f64>, fallback: f64, whole: bool) -> Self {
        let top = top.unwrap_or_else(|| {
            if largest > 0.0 {
                let step = Self::step(largest, whole);
                let k = (largest / step.times(1)).ceil() as u64;
                step.times(k.max(1))
            } else {
                fallback
            }
        });
        let step = Self::step(top, whole);
        let compact = top >= 10_000.0;
        let ticks = (0..)
            .map(|k| (step.times(k), step.label(k, compact)))
            .take_while(|&(value, _)| value <= top * (1.0 + 1e-9))
            .collect();
        Self { top, ticks }
    }

    fn step(top: f64, whole: bool) -> Step {
        let step = Step::for_top(top, 6);
        if whole && step.exponent < 0 {
            Step {
                mantissa: 1,
                exponent: 0,
            }
        } else {
            step
        }
    }

    /// The top as text: the label of the last tick if the top is on it, as
    /// written on the axis, and otherwise the shortest decimal that reads
    /// back as the top, such as a `--ymax` of 0.37 between ticks.
    fn top_text(&self) -> String {
        match self.ticks.last() {
            Some((value, label)) if (value - self.top).abs() <= self.top * 1e-9 => label.clone(),
            _ => self.top.to_string(),
        }
    }

    /// Room the tick labels need on the left, by a guess at their width.
    fn label_room(&self) -> f64 {
        let longest = self
            .ticks
            .iter()
            .map(|(_, label)| label.chars().count())
            .max()
            .unwrap_or(1);
        longest as f64 * 7.0
    }
}

/// Ticks along whole numbers from `first` to `last`: at multiples of a step
/// of 1, 2 or 5 times a power of ten, no more than about `most`, and `first`
/// itself when it is 1, the first position.
fn whole_ticks(first: u64, last: u64, most: u64) -> Vec<u64> {
    let span = (last - first).max(1);
    let step = Step::all()
        .filter(|step| step.exponent >= 0)
        .find(|step| span as f64 / step.times(1) <= most as f64 * (1.0 + 1e-9))
        .map_or(1, |step| step.times(1) as u64);
    let mut ticks: Vec<u64> = (first.div_ceil(step)..=last / step)
        .map(|k| k * step)
        .filter(|&tick| tick >= first)
        .collect();
    // The terminal base, which the damage is about, is always marked. The
    // next tick is a whole step from 0, so at least half a step from 1.
    if first == 1 && ticks.first() != Some(&1) {
        ticks.insert(0, 1);
    }
    ticks
}

/// The start of every plot: the surface, title and subtitle.
fn begin(items: &mut Vec<Item>, height: f64, title: &str, subtitle: &str) {
    items.push(Item::Rect {
        x: 0.0,
        y: 0.0,
        width: WIDTH,
        height,
        fill: SURFACE,
    });
    items.push(text(24.0, 34.0, 18.0, true, INK, Anchor::Start, title));
    items.push(text(
        24.0,
        56.0,
        13.0,
        false,
        SECONDARY_INK,
        Anchor::Start,
        subtitle,
    ));
}

/// A line of text that reads from left to right.
fn text(
    x: f64,
    y: f64,
    size: f64,
    bold: bool,
    fill: Colour,
    anchor: Anchor,
    content: &str,
) -> Item {
    Item::Text(Text {
        x,
        y,
        size,
        bold,
        fill,
        anchor,
        upright: false,
        content: content.to_owned(),
    })
}

/// Horizontal grid lines at the ticks of `axis` across `left..right`, the
/// line at 0 as the baseline.
fn grid(items: &mut Vec<Item>, axis: &Axis, left: f64, right: f64, y: impl Fn(f64) -> f64) {
    for (value, _) in &axis.ticks {
        let at = y(*value).round() + 0.5;
        items.push(Item::Line {
            x1: left,
            y1: at,
            x2: right,
            y2: at,
            stroke: if *value == 0.0 { BASELINE } else { GRID },
            width: 1.0,
            round: false,
        });
    }
}

/// The tick labels of `axis`, right-aligned left of `left`, and the name of
/// the axis turned upright beside them.
fn value_labels(items: &mut Vec<Item>, axis: &Axis, left: f64, name: &str, y: impl Fn(f64) -> f64) {
    for (value, label) in &axis.ticks {
        items.push(text(
            left - 8.0,
            y(*value) + 4.0,
            12.0,
            false,
            SECONDARY_INK,
            Anchor::End,
            label,
        ));
    }
    items.push(Item::Text(Text {
        x: 18.0,
        y: f64::midpoint(y(axis.top), y(0.0)),
        size: 12.0,
        bold: false,
        fill: SECONDARY_INK,
        anchor: Anchor::Middle,
        upright: true,
        content: name.to_owned(),
    }));
}

/// Labels along the bottom of a plot area at `base`: ticks and the axis name.
fn bottom_labels(
    items: &mut Vec<Item>,
    base: f64,
    ticks: &[(f64, String)],
    name: &str,
    left: f64,
    right: f64,
) {
    for (x, label) in ticks {
        items.push(text(
            *x,
            base + 18.0,
            12.0,
            false,
            SECONDARY_INK,
            Anchor::Middle,
            label,
        ));
    }
    items.push(text(
        f64::midpoint(left, right),
        base + 42.0,
        12.0,
        false,
        SECONDARY_INK,
        Anchor::Middle,
        name,
    ));
}

/// "1 read", "12,345 reads".
pub fn reads_text(reads: u64) -> String {
    format!(
        "{} {}",
        grouped(reads),
        if reads == 1 { "read" } else { "reads" }
    )
}

/// What a damage plot shows, for its description.
fn kinds_text(curves: &[&Curve]) -> String {
    let has = |kind: Kind| curves.iter().any(|curve| curve.kind == kind);
    let others = curves
        .iter()
        .filter(|curve| curve.kind == Kind::Other)
        .map(|curve| curve.name.as_str())
        .collect::<std::collections::BTreeSet<_>>()
        .len();
    let mut parts: Vec<String> = [Kind::CToT, Kind::GToA, Kind::Insertions, Kind::Deletions]
        .into_iter()
        .filter(|&kind| has(kind))
        .map(|kind| kind.label().to_owned())
        .collect();
    match others {
        0 => {}
        10 => parts.push("the ten other substitutions".to_owned()),
        1 => parts.push("one other substitution".to_owned()),
        count => parts.push(format!("{count} other substitutions")),
    }
    match parts.as_slice() {
        [] => "no curve".to_owned(),
        [one] => one.clone(),
        [first @ .., last] => format!("{} and {last}", first.join(", ")),
    }
}

impl DamagePlot {
    /// The plot as an SVG document.
    pub fn svg(&self) -> String {
        self.drawing().svg()
    }

    /// The plot, to be written as SVG or PDF.
    pub fn drawing(&self) -> Drawing {
        let positions = self.positions.max(1);
        let ends: &[(&[Curve], bool)] = match self.ends {
            Ends::Both => &[(&self.five_prime, true), (&self.three_prime, false)],
            Ends::Five => &[(&self.five_prime, true)],
            Ends::Three => &[(&self.three_prime, false)],
        };
        let shown: Vec<&Curve> = ends.iter().flat_map(|(curves, _)| curves.iter()).collect();
        let largest = self
            .five_prime
            .iter()
            .chain(&self.three_prime)
            .flat_map(|curve| curve.values.iter().take(positions).flatten())
            .fold(0.0, |most: f64, &value| most.max(value));
        let axis = Axis::new(largest, self.top, 0.05, false);

        let mut items = Vec::new();
        begin(&mut items, HEIGHT, &self.title, &self.subtitle);
        self.legend(&mut items, &shown);

        let left = 32.0 + axis.label_room() + 8.0;
        let gap = 40.0;
        let top = DAMAGE_TOP;
        let base = HEIGHT - BOTTOM;
        let y = |value: f64| base - value / axis.top * (base - top);
        let panel = (WIDTH - left - RIGHT - gap * (ends.len() - 1) as f64) / ends.len() as f64;
        let step = if positions > 1 {
            panel / (positions - 1) as f64
        } else {
            0.0
        };
        let ticks = whole_ticks(1, positions as u64, 6);

        for (index, (curves, five)) in ends.iter().enumerate() {
            let from = left + index as f64 * (panel + gap);
            let to = from + panel;
            // Position 1 at the outer edge: the left of the 5' end, the right
            // of the 3' end.
            let x = |position: usize| {
                if positions == 1 {
                    f64::midpoint(from, to)
                } else if *five {
                    from + (position - 1) as f64 * step
                } else {
                    to - (position - 1) as f64 * step
                }
            };
            grid(&mut items, &axis, from, to, y);
            if index == 0 {
                value_labels(&mut items, &axis, left, "Frequency", y);
            }
            let labels: Vec<(f64, String)> = ticks
                .iter()
                .map(|&tick| (x(tick as usize), tick.to_string()))
                .collect();
            let (name, axis_name) = if *five {
                ("5' end", "Position from the 5' end")
            } else {
                ("3' end", "Position from the 3' end")
            };
            bottom_labels(&mut items, base, &labels, axis_name, from, to);
            items.push(text(
                f64::midpoint(from, to),
                top - 14.0,
                13.0,
                true,
                INK,
                Anchor::Middle,
                name,
            ));

            // A curve is cut off where it leaves its panel, a little outside
            // it so that a line along an edge is drawn whole. Grey first, so
            // that the damage curves lie on top.
            const MARGIN: f64 = 4.0;
            let mut lines = Vec::new();
            for kind in [
                Kind::Other,
                Kind::Deletions,
                Kind::Insertions,
                Kind::GToA,
                Kind::CToT,
            ] {
                let (colour, width) = self.style.of(kind);
                for curve in curves.iter().filter(|curve| curve.kind == kind) {
                    let runs = runs(curve, positions, &x, &y);
                    if !runs.is_empty() {
                        lines.push(Item::Curve {
                            runs,
                            stroke: colour,
                            width,
                            name: curve.name.clone(),
                        });
                    }
                }
            }
            items.push(Item::Clip {
                id: if *five { "five-prime" } else { "three-prime" },
                x: from - MARGIN,
                y: top - MARGIN,
                width: panel + 2.0 * MARGIN,
                height: base - top + 2.0 * MARGIN,
                items: lines,
            });
        }

        let which = match self.ends {
            Ends::Both => "from the 5' and the 3' end",
            Ends::Five => "from the 5' end",
            Ends::Three => "from the 3' end",
        };
        Drawing {
            width: WIDTH,
            height: HEIGHT,
            title: self.title.clone(),
            description: format!(
                "Frequency of {} at positions 1 to {positions} {which}, on one scale from 0 to {}.",
                kinds_text(&shown),
                axis.top_text()
            ),
            items,
        }
    }

    /// Line keys for the kinds of curve drawn, under the subtitle.
    fn legend(&self, items: &mut Vec<Item>, shown: &[&Curve]) {
        let mut x = 24.0;
        for kind in Kind::ALL {
            if !shown.iter().any(|curve| curve.kind == kind) {
                continue;
            }
            let (colour, width) = self.style.of(kind);
            let name = kind.label();
            items.push(Item::Line {
                x1: x,
                y1: 75.5,
                x2: x + 16.0,
                y2: 75.5,
                stroke: colour,
                width,
                round: true,
            });
            items.push(text(
                x + 22.0,
                80.0,
                12.0,
                false,
                SECONDARY_INK,
                Anchor::Start,
                name,
            ));
            x += 22.0 + pdf::text_width(name, 12.0, false) + 20.0;
        }
    }
}

/// The points of a curve, broken where a value is missing.
fn runs(
    curve: &Curve,
    positions: usize,
    x: &dyn Fn(usize) -> f64,
    y: &dyn Fn(f64) -> f64,
) -> Vec<Vec<(f64, f64)>> {
    let mut runs: Vec<Vec<(f64, f64)>> = Vec::new();
    let mut run = Vec::new();
    for (index, value) in curve.values.iter().take(positions).enumerate() {
        match value {
            Some(value) => run.push((x(index + 1), y(*value))),
            None => {
                if !run.is_empty() {
                    runs.push(std::mem::take(&mut run));
                }
            }
        }
    }
    if !run.is_empty() {
        runs.push(run);
    }
    runs
}

impl Histogram {
    /// The plot as an SVG document.
    pub fn svg(&self) -> String {
        self.drawing().svg()
    }

    /// The plot, to be written as SVG or PDF.
    pub fn drawing(&self) -> Drawing {
        let all = || self.panels.iter().flat_map(|panel| panel.bins.iter());
        let reads: u64 = all().map(|&(_, count)| count).sum();
        let largest = all().map(|&(_, count)| count).max().unwrap_or(0);
        let first = all().map(|&(value, _)| value).min().unwrap_or(0);
        let last = all().map(|&(value, _)| value).max().unwrap_or(0);
        let axis = Axis::new(largest as f64, None, 1.0, true);

        // One panel fills the plot area; several are shorter, with room for
        // their names above them.
        let count = self.panels.len().max(1);
        let tall = if count == 1 {
            HEIGHT - TOP - BOTTOM
        } else {
            160.0
        };
        let gap = 40.0;
        let area = if self.panels.iter().any(|panel| panel.name.is_some()) {
            TOP + 24.0
        } else {
            TOP
        };
        let height = area + tall * count as f64 + gap * (count - 1) as f64 + BOTTOM;

        let subtitle = self
            .subtitle
            .clone()
            .unwrap_or_else(|| format!("{} of {}", self.what, reads_text(reads)));
        let mut items = Vec::new();
        begin(&mut items, height, &self.title, &subtitle);

        let left = 32.0 + axis.label_room() + 8.0;
        let right = WIDTH - RIGHT;
        let slots = f64::from(last - first + 1);
        let slot = (right - left) / slots;
        let x = |value: u32| left + (f64::from(value - first) + 0.5) * slot;
        // Columns no wider than 24 pixels, 2 pixels apart where there is
        // room; side by side where there is not.
        let width = if slot >= 4.0 {
            (slot - 2.0).min(24.0)
        } else {
            slot
        };

        for (index, panel) in self.panels.iter().enumerate() {
            let top = area + index as f64 * (tall + gap);
            let base = top + tall;
            let y = |value: f64| base - value / axis.top * (base - top);
            grid(&mut items, &axis, left, right, y);
            value_labels(&mut items, &axis, left, "Reads", y);
            if let Some(name) = &panel.name {
                items.push(text(left, top - 12.0, 13.0, true, INK, Anchor::Start, name));
            }
            if panel.bins.iter().all(|&(_, count)| count == 0) {
                items.push(text(
                    f64::midpoint(left, right),
                    f64::midpoint(top, base),
                    13.0,
                    false,
                    SECONDARY_INK,
                    Anchor::Middle,
                    "No reads",
                ));
            }
            for &(value, count) in &panel.bins {
                if count == 0 {
                    continue;
                }
                let column_top = y(count as f64);
                let from = x(value) - width / 2.0;
                let name = match &panel.name {
                    Some(panel) => format!("{panel}, {value}: {}", reads_text(count)),
                    None => format!("{value}: {}", reads_text(count)),
                };
                items.push(Item::Column {
                    left: from,
                    right: from + width,
                    base,
                    top: column_top,
                    radius: 4.0_f64.min(width / 2.0).min(base - column_top),
                    fill: COLUMNS,
                    name,
                });
            }
        }
        let ticks: Vec<(f64, String)> = if reads == 0 {
            Vec::new()
        } else {
            whole_ticks(u64::from(first), u64::from(last), 8)
                .into_iter()
                .map(|tick| (x(tick as u32), tick.to_string()))
                .collect()
        };
        bottom_labels(&mut items, height - BOTTOM, &ticks, &self.axis, left, right);

        let panels = match self.panels.as_slice() {
            [_] | [] => String::new(),
            panels => format!(
                ", one panel each for {}",
                panels
                    .iter()
                    .map(|panel| panel.name.as_deref().unwrap_or("all"))
                    .collect::<Vec<_>>()
                    .join(" and ")
            ),
        };
        let description = if reads == 0 {
            format!("{}: no reads.", self.what)
        } else {
            format!(
                "{} from {first} to {last}{panels}, as columns of the number of reads, \
                 on a scale from 0 to {}.",
                self.what,
                axis.top_text()
            )
        };
        Drawing {
            width: WIDTH,
            height,
            title: self.title.clone(),
            description,
            items,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn steps_are_one_two_or_five_times_a_power_of_ten() {
        let found: Vec<f64> = [0.37, 0.4, 0.05, 0.051, 1.0, 7.0, 60.0, 4_700.0, 104_000.0]
            .iter()
            .map(|&top| Step::for_top(top, 5).times(1))
            .collect();
        assert_eq!(
            found,
            [0.1, 0.1, 0.01, 0.02, 0.2, 2.0, 20.0, 1_000.0, 50_000.0]
        );
    }

    #[test]
    fn tick_labels_have_the_decimals_of_the_step() {
        let axis = Axis::new(0.37, None, 0.05, false);
        let labels: Vec<&str> = axis.ticks.iter().map(|(_, label)| label.as_str()).collect();
        assert_eq!(labels, ["0.0", "0.1", "0.2", "0.3", "0.4"]);
        assert_eq!(axis.top, 0.4);

        let axis = Axis::new(0.051, None, 0.05, false);
        let labels: Vec<&str> = axis.ticks.iter().map(|(_, label)| label.as_str()).collect();
        assert_eq!(
            labels,
            ["0.00", "0.01", "0.02", "0.03", "0.04", "0.05", "0.06"]
        );

        let axis = Axis::new(104_000.0, None, 1.0, true);
        assert_eq!(axis.top, 120_000.0);
    }

    #[test]
    fn a_given_top_is_kept_and_the_ticks_stay_below_it() {
        let axis = Axis::new(0.9, Some(0.3), 0.05, false);
        assert_eq!(axis.top, 0.3);
        let labels: Vec<&str> = axis.ticks.iter().map(|(_, label)| label.as_str()).collect();
        assert_eq!(
            labels,
            ["0.00", "0.05", "0.10", "0.15", "0.20", "0.25", "0.30"]
        );
        let axis = Axis::new(0.9, Some(0.4), 0.05, false);
        let labels: Vec<&str> = axis.ticks.iter().map(|(_, label)| label.as_str()).collect();
        assert_eq!(labels, ["0.0", "0.1", "0.2", "0.3", "0.4"]);
        let axis = Axis::new(0.9, Some(0.25), 0.05, false);
        let labels: Vec<&str> = axis.ticks.iter().map(|(_, label)| label.as_str()).collect();
        assert_eq!(labels, ["0.00", "0.05", "0.10", "0.15", "0.20", "0.25"]);
        assert_eq!(axis.top_text(), "0.25");

        // A top between two ticks: the last tick is below it, and the top is
        // said as it was given.
        let axis = Axis::new(0.9, Some(0.37), 0.05, false);
        let labels: Vec<&str> = axis.ticks.iter().map(|(_, label)| label.as_str()).collect();
        assert_eq!(labels, ["0.0", "0.1", "0.2", "0.3"]);
        assert_eq!(axis.top_text(), "0.37");
        assert_eq!(Axis::new(0.051, None, 0.05, false).top_text(), "0.06");
        assert_eq!(Axis::new(104_000.0, None, 1.0, true).top_text(), "120K");
    }

    #[test]
    fn counts_are_whole_and_compact_from_ten_thousand() {
        let labels = |largest: f64| -> Vec<String> {
            Axis::new(largest, None, 1.0, true)
                .ticks
                .into_iter()
                .map(|(_, label)| label)
                .collect()
        };
        assert_eq!(labels(3.0), ["0", "1", "2", "3"]);
        assert_eq!(
            labels(4_700.0),
            ["0", "1,000", "2,000", "3,000", "4,000", "5,000"]
        );
        assert_eq!(labels(12_400.0), ["0", "5K", "10K", "15K"]);
        assert_eq!(
            labels(2_400_000.0),
            ["0", "500K", "1M", "1.5M", "2M", "2.5M"]
        );
        assert_eq!(labels(0.0), ["0", "1"]);
    }

    #[test]
    fn whole_ticks_mark_the_first_position() {
        assert_eq!(whole_ticks(1, 25, 6), [1, 5, 10, 15, 20, 25]);
        assert_eq!(whole_ticks(1, 5, 6), [1, 2, 3, 4, 5]);
        assert_eq!(whole_ticks(1, 1, 6), [1]);
        assert_eq!(whole_ticks(1, 300, 6), [1, 50, 100, 150, 200, 250, 300]);
        assert_eq!(whole_ticks(30, 69, 8), [30, 35, 40, 45, 50, 55, 60, 65]);
        assert_eq!(whole_ticks(0, 3, 8), [0, 1, 2, 3]);
    }

    #[test]
    fn thousands_are_grouped() {
        assert_eq!(grouped(1_234_567), "1,234,567");
        assert_eq!(grouped(999), "999");
    }
}
