//! The plots of a Markov chain: a page with one small plot for each
//! parameter, of its value along the chain or of how often it has a value.

use super::drawing::{Anchor, Drawing, Item};
use super::{COLUMNS, GRID, SECONDARY_INK, WIDTH, begin, text};

/// Rows of points in a trace, and columns in a histogram.
const SLICES: usize = 250;
const BINS: usize = 40;
/// Size of a small plot, and the room around it.
const ACROSS: usize = 2;
const TALL: f64 = 130.0;
const TOP: f64 = 84.0;
const GAP: f64 = 58.0;
const LABELS: f64 = 66.0;

/// The draws of one parameter.
#[derive(Clone, Debug)]
pub struct Trace<'a> {
    /// Its name.
    pub name: &'a str,
    /// Its values, in the order in which they were drawn.
    pub draws: &'a [f64],
}

/// Ticks at 1, 2 or 5 times a power of ten within a range, at most five, with
/// their labels.
fn ticks(from: f64, to: f64) -> Vec<(f64, String)> {
    let span = to - from;
    if span.is_nan() || span <= 0.0 || !span.is_finite() {
        return vec![(from, format!("{from}"))];
    }
    // A power of ten as a number to multiply with or to divide by, which
    // keeps the ticks exact.
    let mut places = 0_usize;
    let (mut large, mut small) = (1.0, 1.0);
    while span / large >= 10.0 {
        large *= 10.0;
    }
    while span * small < 1.0 && places < 15 {
        small *= 10.0;
        places += 1;
    }
    let (unit, places) = if large > 1.0 {
        (large, 0)
    } else {
        (1.0, places)
    };
    // One of these is wide enough: the span is below ten units.
    for (step, more) in [(0.2, 1), (0.5, 1), (1.0, 0), (2.0, 0), (5.0, 0)] {
        let of = |k: f64| k * step * unit / small;
        let (first, last) = ((from / of(1.0)).ceil(), (to / of(1.0)).floor());
        if last - first <= 4.0 {
            let places = if unit > 1.0 { 0 } else { places + more };
            return (0..=(last - first).max(0.0) as i32)
                .map(|i| of(first + f64::from(i)))
                // No minus sign for a zero.
                .map(|value| if value == 0.0 { 0.0 } else { value })
                .map(|value| (value, format!("{value:.places$}")))
                .collect();
        }
    }
    Vec::new()
}

/// The least and the largest of some numbers.
fn range(values: &[f64]) -> (f64, f64) {
    values
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(least, most), &x| {
            (least.min(x), most.max(x))
        })
}

/// Where a small plot is.
struct Place {
    left: f64,
    right: f64,
    top: f64,
    bottom: f64,
}

/// The page, with `fill` drawing each small plot.
fn page(
    title: &str,
    subtitle: &str,
    what: &str,
    traces: &[Trace<'_>],
    fill: impl Fn(&mut Vec<Item>, &Place, &Trace<'_>),
) -> Drawing {
    let rows = traces.len().div_ceil(ACROSS);
    let height = TOP + rows as f64 * (TALL + GAP);
    let mut items = Vec::new();
    begin(&mut items, height, title, subtitle);
    let wide = WIDTH / ACROSS as f64;
    for (index, trace) in traces.iter().enumerate() {
        let place = Place {
            left: (index % ACROSS) as f64 * wide + LABELS,
            right: ((index % ACROSS) + 1) as f64 * wide - 24.0,
            top: TOP + (index / ACROSS) as f64 * (TALL + GAP) + 16.0,
            bottom: TOP + (index / ACROSS) as f64 * (TALL + GAP) + 16.0 + TALL,
        };
        items.push(text(
            place.left,
            place.top - 8.0,
            13.0,
            true,
            super::INK,
            Anchor::Start,
            trace.name,
        ));
        if !trace.draws.is_empty() {
            fill(&mut items, &place, trace);
        }
    }
    Drawing {
        width: WIDTH,
        height,
        title: title.to_owned(),
        description: format!(
            "{what} of {}, a small plot each.",
            traces
                .iter()
                .map(|trace| trace.name)
                .collect::<Vec<_>>()
                .join(", ")
        ),
        items,
    }
}

fn line(x1: f64, y1: f64, x2: f64, y2: f64) -> Item {
    Item::Line {
        x1,
        y1,
        x2,
        y2,
        stroke: GRID,
        width: 1.0,
        round: false,
    }
}

/// The values along the chain. A chain is far longer than the plot is wide,
/// so each point of the width has a line from the least to the largest value
/// of its part of the chain.
pub fn traces(title: &str, subtitle: &str, traces: &[Trace<'_>]) -> Drawing {
    page(
        title,
        subtitle,
        "The values along the chain",
        traces,
        |items, place, trace| {
            let (least, most) = range(trace.draws);
            let room = if most > least { most - least } else { 1.0 };
            let y = |value: f64| place.bottom - (value - least) / room * (place.bottom - place.top);
            for (value, label) in ticks(least, most) {
                items.push(line(place.left, y(value), place.right, y(value)));
                items.push(text(
                    place.left - 6.0,
                    y(value) + 4.0,
                    11.0,
                    false,
                    SECONDARY_INK,
                    Anchor::End,
                    &label,
                ));
            }
            let n = trace.draws.len();
            let slices = SLICES.min(n);
            let mut points = Vec::with_capacity(2 * slices);
            for slice in 0..slices {
                let part = &trace.draws[slice * n / slices..(slice + 1) * n / slices];
                let (low, high) = range(part);
                let x =
                    place.left + (slice as f64 + 0.5) / slices as f64 * (place.right - place.left);
                points.push((x, y(low)));
                points.push((x, y(high)));
            }
            items.push(Item::Curve {
                runs: vec![points],
                stroke: COLUMNS,
                width: 1.0,
                name: trace.name.to_owned(),
            });
            for (x, anchor, label) in [
                (place.left, Anchor::Start, "1".to_owned()),
                (place.right, Anchor::End, super::grouped(n as u64)),
            ] {
                items.push(text(
                    x,
                    place.bottom + 16.0,
                    11.0,
                    false,
                    SECONDARY_INK,
                    anchor,
                    &label,
                ));
            }
        },
    )
}

/// How often each parameter has a value.
pub fn histograms(title: &str, subtitle: &str, traces: &[Trace<'_>]) -> Drawing {
    page(
        title,
        subtitle,
        "Histograms",
        traces,
        |items, place, trace| {
            let (least, most) = range(trace.draws);
            let room = if most > least { most - least } else { 1.0 };
            let mut bins = [0_u32; BINS];
            for value in trace.draws {
                let bin = (value - least) / room * BINS as f64;
                bins[(bin as usize).min(BINS - 1)] += 1;
            }
            let highest = f64::from(*bins.iter().max().expect("there are bins"));
            let wide = place.right - place.left;
            for (bin, &count) in bins.iter().enumerate() {
                if count > 0 {
                    let tall = f64::from(count) / highest * (place.bottom - place.top);
                    items.push(Item::Rect {
                        x: place.left + bin as f64 / BINS as f64 * wide,
                        y: place.bottom - tall,
                        width: wide / BINS as f64 - 0.5,
                        height: tall,
                        fill: COLUMNS,
                    });
                }
            }
            items.push(line(place.left, place.bottom, place.right, place.bottom));
            for (value, label) in ticks(least, most) {
                let x = place.left + (value - least) / room * wide;
                items.push(line(x, place.bottom, x, place.bottom + 4.0));
                items.push(text(
                    x,
                    place.bottom + 17.0,
                    11.0,
                    false,
                    SECONDARY_INK,
                    Anchor::Middle,
                    &label,
                ));
            }
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ticks_are_round_and_within_the_range() {
        for (from, to, expected) in [
            (0.0, 1.0, "0.0 0.5 1.0"),
            (0.0033, 0.0068, "0.004 0.005 0.006"),
            (-385.2, -376.5, "-384 -382 -380 -378"),
            (0.23, 0.31, "0.24 0.26 0.28 0.30"),
            (12.0, 1480.0, "500 1000"),
            (-0.4, 0.9, "0.0 0.5"),
        ] {
            let labels: Vec<_> = ticks(from, to)
                .into_iter()
                .map(|(_, label)| label)
                .collect();
            assert_eq!(labels.join(" "), expected);
        }
        assert_eq!(ticks(1.0, 1.0).len(), 1);
    }

    #[test]
    fn a_page_has_every_parameter_and_every_draw() {
        let draws: Vec<f64> = (0..1_000).map(|i| f64::from(i % 100)).collect();
        let names = ["theta", "rho", "lambda"];
        let all: Vec<Trace<'_>> = names
            .iter()
            .map(|name| Trace {
                name,
                draws: &draws,
            })
            .collect();
        for drawing in [traces("T", "S", &all), histograms("H", "S", &all)] {
            let svg = drawing.svg();
            assert!(names.iter().all(|name| svg.contains(name)), "{svg}");
        }
        // One value alone, and none.
        for draws in [&[0.5; 10][..], &[]] {
            let one = [Trace { name: "rho", draws }];
            assert!(!traces("T", "S", &one).svg().contains("NaN"));
            assert!(!histograms("T", "S", &one).svg().contains("NaN"));
        }
    }
}
