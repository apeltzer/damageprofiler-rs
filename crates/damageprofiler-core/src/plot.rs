//! The plots of `profile`, as SVG.
//!
//! [`DamagePlot`] draws the substitution frequencies by position at both ends
//! of the molecule, side by side on one scale: the 5' end on the left with
//! position 1 at its left edge, the 3' end on the right with position 1 at
//! its right edge, so that both ends of the molecule face outwards. `C>T` and
//! `G>A` are drawn in colour, the ten other substitutions in grey.
//! [`Histogram`] draws a count per whole number as columns, for read lengths
//! and edit distances.
//!
//! The plots are static images. Every number in them is written with two
//! decimals at most, from additions, multiplications and divisions only, so
//! that a plot is the same file on every platform
//! (`docs/decisions/0008-determinism.md`).

use std::fmt::Write as _;

/// Width and height of a plot, in pixels.
const WIDTH: f64 = 720.0;
const HEIGHT: f64 = 420.0;

/// Colours: the chart surface, inks, grid, and the series.
const SURFACE: &str = "#ffffff";
const INK: &str = "#191919";
const SECONDARY_INK: &str = "#666666";
const GRID: &str = "#e7e7e7";
const BASELINE: &str = "#c2c2c2";
const OTHER: &str = "#c8c8c8";
const C_TO_T: &str = "#ec4647";
const G_TO_A: &str = "#257de0";
const COLUMNS: &str = "#257de0";

const FONT: &str = "system-ui, -apple-system, 'Segoe UI', sans-serif";

/// Where the plot area begins: below title and subtitle in a histogram, and
/// below the legend and the names of the ends in the damage plot.
const TOP: f64 = 84.0;
const DAMAGE_TOP: f64 = 124.0;
/// Room below it: tick labels and the axis name.
const BOTTOM: f64 = 56.0;
const RIGHT: f64 = 24.0;

/// Which substitution a curve is, for its colour.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// `C>T`, the damage of the 5' end of double-stranded libraries.
    CToT,
    /// `G>A`, the damage of their 3' end.
    GToA,
    /// Any other substitution.
    Other,
}

/// One substitution's frequency at each position, position 1 first; `None`
/// where the reference base was not covered.
#[derive(Clone, Debug, PartialEq)]
pub struct Curve {
    /// Its name, such as `C>T`.
    pub name: String,
    /// What it is drawn as.
    pub kind: Kind,
    /// The frequencies.
    pub values: Vec<Option<f64>>,
}

/// The substitution frequencies at both ends of the molecule.
#[derive(Clone, Debug, PartialEq)]
pub struct DamagePlot {
    /// The title, such as the name of the input.
    pub title: String,
    /// Reads counted, for the subtitle.
    pub reads: u64,
    /// Positions shown from each end; curves with more values are cut.
    pub positions: usize,
    /// The top of the frequency axis; chosen from the data if `None`.
    pub top: Option<f64>,
    /// The curves at the 5' end.
    pub five_prime: Vec<Curve>,
    /// The curves at the 3' end, position 1 being the last base.
    pub three_prime: Vec<Curve>,
}

/// A count for each whole number, drawn as columns.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Histogram {
    /// The title, such as the name of the input.
    pub title: String,
    /// What is counted, for the subtitle: "Read lengths".
    pub what: String,
    /// The name of the horizontal axis.
    pub axis: String,
    /// `[value, count]` pairs, smallest value first.
    pub bins: Vec<(u32, u64)>,
}

/// Text with the five characters that XML gives a meaning escaped.
fn escape(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for c in text.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            c if c.is_control() => out.push(' '),
            c => out.push(c),
        }
    }
    out
}

/// A coordinate, with at most two decimals.
fn n(value: f64) -> String {
    let text = format!("{value:.2}");
    let text = text.trim_end_matches('0').trim_end_matches('.');
    if text == "-0" {
        "0".to_owned()
    } else {
        text.to_owned()
    }
}

/// A whole number with a comma between thousands: `12,345`.
fn grouped(value: u64) -> String {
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

/// The start of every plot: the document, its accessible name and
/// description, the surface, and the title and subtitle.
fn begin(out: &mut String, title: &str, subtitle: &str, description: &str) {
    let _ = write!(
        out,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{h}\" viewBox=\"0 0 {w} {h}\" \
         role=\"img\" aria-labelledby=\"title description\" font-family=\"{FONT}\">\n\
         <title id=\"title\">{t}</title>\n<desc id=\"description\">{d}</desc>\n\
         <rect width=\"{w}\" height=\"{h}\" fill=\"{SURFACE}\"/>\n\
         <text x=\"24\" y=\"34\" font-size=\"18\" font-weight=\"600\" fill=\"{INK}\">{t}</text>\n\
         <text x=\"24\" y=\"56\" font-size=\"13\" fill=\"{SECONDARY_INK}\">{s}</text>\n",
        w = n(WIDTH),
        h = n(HEIGHT),
        t = escape(title),
        s = escape(subtitle),
        d = escape(description),
    );
}

/// Horizontal grid lines at the ticks of `axis` across `left..right`, the
/// line at 0 as the baseline.
fn grid(out: &mut String, axis: &Axis, left: f64, right: f64, y: impl Fn(f64) -> f64) {
    for (value, _) in &axis.ticks {
        let colour = if *value == 0.0 { BASELINE } else { GRID };
        let _ = writeln!(
            out,
            "<line x1=\"{}\" x2=\"{}\" y1=\"{yy}\" y2=\"{yy}\" stroke=\"{colour}\" stroke-width=\"1\"/>",
            n(left),
            n(right),
            yy = n(y(*value).round() + 0.5),
        );
    }
}

/// The tick labels of `axis`, right-aligned left of `left`, and the name of
/// the axis turned upright beside them.
fn value_labels(out: &mut String, axis: &Axis, left: f64, name: &str, y: impl Fn(f64) -> f64) {
    for (value, label) in &axis.ticks {
        let _ = writeln!(
            out,
            "<text x=\"{}\" y=\"{}\" font-size=\"12\" fill=\"{SECONDARY_INK}\" text-anchor=\"end\">{}</text>",
            n(left - 8.0),
            n(y(*value) + 4.0),
            escape(label),
        );
    }
    let middle = (y(axis.top) + y(0.0)) / 2.0;
    let _ = writeln!(
        out,
        "<text x=\"18\" y=\"{m}\" font-size=\"12\" fill=\"{SECONDARY_INK}\" text-anchor=\"middle\" \
         transform=\"rotate(-90 18 {m})\">{}</text>",
        escape(name),
        m = n(middle),
    );
}

/// Labels along the bottom of a plot area: ticks and the axis name.
fn bottom_labels(out: &mut String, ticks: &[(f64, String)], name: &str, left: f64, right: f64) {
    let base = HEIGHT - BOTTOM;
    for (x, label) in ticks {
        let _ = writeln!(
            out,
            "<text x=\"{}\" y=\"{}\" font-size=\"12\" fill=\"{SECONDARY_INK}\" text-anchor=\"middle\">{}</text>",
            n(*x),
            n(base + 18.0),
            escape(label),
        );
    }
    let _ = writeln!(
        out,
        "<text x=\"{}\" y=\"{}\" font-size=\"12\" fill=\"{SECONDARY_INK}\" text-anchor=\"middle\">{}</text>",
        n(f64::midpoint(left, right)),
        n(base + 42.0),
        escape(name),
    );
}

/// "1 read", "12,345 reads".
fn reads_text(reads: u64) -> String {
    format!(
        "{} {}",
        grouped(reads),
        if reads == 1 { "read" } else { "reads" }
    )
}

impl DamagePlot {
    /// The plot as an SVG document.
    pub fn svg(&self) -> String {
        let positions = self.positions.max(1);
        let shown = |curves: &[Curve]| -> f64 {
            curves
                .iter()
                .flat_map(|curve| curve.values.iter().take(positions).flatten())
                .fold(0.0, |most: f64, &value| most.max(value))
        };
        let largest = shown(&self.five_prime).max(shown(&self.three_prime));
        let axis = Axis::new(largest, self.top, 0.05, false);

        let mut out = String::new();
        begin(
            &mut out,
            &self.title,
            &format!(
                "{}; substitution frequency by position from each end of the molecule",
                reads_text(self.reads)
            ),
            &format!(
                "Frequency of C>T, G>A and the ten other substitutions at positions 1 to {positions} \
                 from the 5' and the 3' end, on one scale from 0 to {}.",
                axis.top_text()
            ),
        );
        self.legend(&mut out);

        let left = 32.0 + axis.label_room() + 8.0;
        let gap = 40.0;
        let panel = (WIDTH - left - RIGHT - gap) / 2.0;
        let top = DAMAGE_TOP;
        let base = HEIGHT - BOTTOM;
        let y = |value: f64| base - value / axis.top * (base - top);
        let five = (left, left + panel);
        let three = (left + panel + gap, WIDTH - RIGHT);

        // A curve is cut off where it leaves its panel, a little outside it
        // so that a line along an edge is drawn whole.
        const MARGIN: f64 = 4.0;
        let _ = writeln!(
            out,
            "<defs>\n<clipPath id=\"five-prime\"><rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\"/></clipPath>\n\
             <clipPath id=\"three-prime\"><rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\"/></clipPath>\n</defs>",
            n(five.0 - MARGIN),
            n(top - MARGIN),
            n(panel + 2.0 * MARGIN),
            n(base - top + 2.0 * MARGIN),
            n(three.0 - MARGIN),
            n(top - MARGIN),
            n(panel + 2.0 * MARGIN),
            n(base - top + 2.0 * MARGIN),
        );
        for (from, to) in [five, three] {
            grid(&mut out, &axis, from, to, y);
        }
        value_labels(&mut out, &axis, left, "Frequency", y);

        // Position 1 at the outer edge of each panel.
        let step = if positions > 1 {
            panel / (positions - 1) as f64
        } else {
            0.0
        };
        let x_five = |position: usize| {
            if positions > 1 {
                five.0 + (position - 1) as f64 * step
            } else {
                f64::midpoint(five.0, five.1)
            }
        };
        let x_three = |position: usize| {
            if positions > 1 {
                three.1 - (position - 1) as f64 * step
            } else {
                f64::midpoint(three.0, three.1)
            }
        };
        let ticks = whole_ticks(1, positions as u64, 6);
        let labels = |x: &dyn Fn(usize) -> f64| -> Vec<(f64, String)> {
            ticks
                .iter()
                .map(|&tick| (x(tick as usize), tick.to_string()))
                .collect()
        };
        bottom_labels(
            &mut out,
            &labels(&x_five),
            "Position from the 5' end",
            five.0,
            five.1,
        );
        bottom_labels(
            &mut out,
            &labels(&x_three),
            "Position from the 3' end",
            three.0,
            three.1,
        );
        for ((from, to), name) in [(five, "5' end"), (three, "3' end")] {
            let _ = writeln!(
                out,
                "<text x=\"{}\" y=\"{}\" font-size=\"13\" font-weight=\"600\" fill=\"{INK}\" text-anchor=\"middle\">{name}</text>",
                n(f64::midpoint(from, to)),
                n(top - 14.0),
            );
        }

        for (curves, x, clip) in [
            (
                &self.five_prime,
                &x_five as &dyn Fn(usize) -> f64,
                "five-prime",
            ),
            (&self.three_prime, &x_three, "three-prime"),
        ] {
            let _ = writeln!(
                out,
                "<g clip-path=\"url(#{clip})\" fill=\"none\" stroke-linejoin=\"round\" stroke-linecap=\"round\">"
            );
            // Grey first, so that the two damage curves lie on top.
            for kind in [Kind::Other, Kind::GToA, Kind::CToT] {
                for curve in curves.iter().filter(|curve| curve.kind == kind) {
                    line(&mut out, curve, positions, x, &y);
                }
            }
            out.push_str("</g>\n");
        }
        out.push_str("</svg>\n");
        out
    }

    /// Line keys for the two damage curves and the others, under the subtitle.
    fn legend(&self, out: &mut String) {
        let mut x = 24.0;
        for (name, colour, width) in [
            ("C>T", C_TO_T, 2),
            ("G>A", G_TO_A, 2),
            ("other substitutions", OTHER, 1),
        ] {
            let _ = writeln!(
                out,
                "<line x1=\"{}\" x2=\"{}\" y1=\"75.5\" y2=\"75.5\" stroke=\"{colour}\" stroke-width=\"{width}\" stroke-linecap=\"round\"/>\n\
                 <text x=\"{}\" y=\"80\" font-size=\"12\" fill=\"{SECONDARY_INK}\">{}</text>",
                n(x),
                n(x + 16.0),
                n(x + 22.0),
                escape(name),
            );
            x += 22.0 + name.chars().count() as f64 * 7.0 + 20.0;
        }
    }
}

/// One curve as a path, broken where a value is missing. A point with no
/// neighbour is drawn as a dot, so that it is seen.
fn line(
    out: &mut String,
    curve: &Curve,
    positions: usize,
    x: &dyn Fn(usize) -> f64,
    y: &dyn Fn(f64) -> f64,
) {
    let (colour, width) = match curve.kind {
        Kind::CToT => (C_TO_T, 2.0),
        Kind::GToA => (G_TO_A, 2.0),
        Kind::Other => (OTHER, 1.0),
    };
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
    if runs.is_empty() {
        return;
    }
    let mut path = String::new();
    let mut dots = Vec::new();
    for run in &runs {
        if let [(x, y)] = run[..] {
            dots.push((x, y));
            continue;
        }
        for (index, (x, y)) in run.iter().enumerate() {
            let _ = write!(
                path,
                "{}{} {}",
                if index == 0 {
                    if path.is_empty() { "M" } else { " M" }
                } else {
                    " L"
                },
                n(*x),
                n(*y)
            );
        }
    }
    let name = escape(&curve.name);
    if !path.is_empty() {
        let _ = writeln!(
            out,
            "<path d=\"{path}\" stroke=\"{colour}\" stroke-width=\"{}\"><title>{name}</title></path>",
            n(width)
        );
    }
    for (x, y) in dots {
        let _ = writeln!(
            out,
            "<circle cx=\"{}\" cy=\"{}\" r=\"{}\" fill=\"{colour}\" stroke=\"none\"><title>{name}</title></circle>",
            n(x),
            n(y),
            n(width + 1.0)
        );
    }
}

impl Histogram {
    /// The plot as an SVG document.
    pub fn svg(&self) -> String {
        let reads: u64 = self.bins.iter().map(|&(_, count)| count).sum();
        let largest = self.bins.iter().map(|&(_, count)| count).max().unwrap_or(0);
        let axis = Axis::new(largest as f64, None, 1.0, true);

        let mut out = String::new();
        let first = self.bins.first().map_or(0, |&(value, _)| value);
        let last = self.bins.last().map_or(0, |&(value, _)| value);
        begin(
            &mut out,
            &self.title,
            &format!("{} of {}", self.what, reads_text(reads)),
            &if self.bins.is_empty() {
                format!("{}: no reads.", self.what)
            } else {
                format!(
                    "{} from {first} to {last}, as columns of the number of reads, \
                     on a scale from 0 to {}.",
                    self.what,
                    axis.top_text()
                )
            },
        );

        let left = 32.0 + axis.label_room() + 8.0;
        let right = WIDTH - RIGHT;
        let top = TOP;
        let base = HEIGHT - BOTTOM;
        let y = |value: f64| base - value / axis.top * (base - top);
        grid(&mut out, &axis, left, right, y);
        value_labels(&mut out, &axis, left, "Reads", y);

        let slots = f64::from(last - first + 1);
        let slot = (right - left) / slots;
        let x = |value: u32| left + (f64::from(value - first) + 0.5) * slot;
        let ticks: Vec<(f64, String)> = if self.bins.is_empty() {
            Vec::new()
        } else {
            whole_ticks(u64::from(first), u64::from(last), 8)
                .into_iter()
                .map(|tick| (x(tick as u32), tick.to_string()))
                .collect()
        };
        bottom_labels(&mut out, &ticks, &self.axis, left, right);
        if self.bins.is_empty() {
            let _ = writeln!(
                out,
                "<text x=\"{}\" y=\"{}\" font-size=\"13\" fill=\"{SECONDARY_INK}\" text-anchor=\"middle\">No reads</text>",
                n(f64::midpoint(left, right)),
                n(f64::midpoint(top, base)),
            );
        }

        // Columns no wider than 24 pixels, 2 pixels apart where there is
        // room; side by side where there is not.
        let width = if slot >= 4.0 {
            (slot - 2.0).min(24.0)
        } else {
            slot
        };
        let _ = writeln!(out, "<g fill=\"{COLUMNS}\">");
        for &(value, count) in &self.bins {
            if count == 0 {
                continue;
            }
            let height = base - y(count as f64);
            let from = x(value) - width / 2.0;
            let radius = 4.0_f64.min(width / 2.0).min(height);
            let _ = writeln!(
                out,
                "<path d=\"M{x0} {b} L{x0} {r0} Q{x0} {t} {r1} {t} L{r2} {t} Q{x1} {t} {x1} {r0} L{x1} {b} Z\">\
                 <title>{value}: {}</title></path>",
                reads_text(count),
                x0 = n(from),
                x1 = n(from + width),
                b = n(base),
                t = n(base - height),
                r0 = n(base - height + radius),
                r1 = n(from + radius),
                r2 = n(from + width - radius),
            );
        }
        out.push_str("</g>\n</svg>\n");
        out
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
    fn coordinates_have_two_decimals_at_most() {
        assert_eq!(n(1.0), "1");
        assert_eq!(n(1.5), "1.5");
        assert_eq!(n(1.256), "1.26");
        assert_eq!(n(-0.001), "0");
        assert_eq!(grouped(1_234_567), "1,234,567");
        assert_eq!(grouped(999), "999");
    }

    #[test]
    fn text_is_escaped() {
        assert_eq!(
            escape("a<b & 'c'\t\"d\""),
            "a&lt;b &amp; &apos;c&apos; &quot;d&quot;"
        );
    }
}
