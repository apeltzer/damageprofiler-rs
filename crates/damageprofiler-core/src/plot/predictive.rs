//! The posterior-predictive plot of the damage model: the frequencies in the
//! data as lines, and the ranges in which those of reads from the fitted
//! model lie as bars with a dot at the mean.

use super::drawing::{Anchor, Drawing, Item};
use super::{
    Axis, BOTTOM, DAMAGE_TOP, HEIGHT, INK, RIGHT, SECONDARY_INK, Style, WIDTH, begin,
    bottom_labels, grid, pdf, text, value_labels,
};
use crate::briggs::predict::{Prediction, Predictions};

/// The plot. The first `five_prime` rows are from the 5' end inwards, the
/// others from the inside to the 3' end.
pub fn predictive(title: &str, subtitle: &str, rows: &[Predictions], five_prime: usize) -> Drawing {
    let style = Style::NATIVE;
    let kinds = [
        (
            "other substitutions, mean",
            style.other,
            rows.iter().map(|r| r.others).collect(),
        ),
        ("G>A", style.g_to_a, rows.iter().map(|r| r.g_to_a).collect()),
        (
            "C>T",
            style.c_to_t,
            rows.iter().map(|r| r.c_to_t).collect::<Vec<Prediction>>(),
        ),
    ];
    let largest = kinds
        .iter()
        .flat_map(|(_, _, rows)| rows)
        .fold(0.0_f64, |most, p| {
            most.max(p.upper).max(p.observed.unwrap_or(0.0))
        });
    let axis = Axis::new(largest, None, 0.05, false);
    let mut items = Vec::new();
    begin(&mut items, HEIGHT, title, subtitle);

    let left = 32.0 + axis.label_room() + 8.0;
    let right = WIDTH - RIGHT;
    let base = HEIGHT - BOTTOM;
    let y = |value: f64| base - value / axis.top * (base - DAMAGE_TOP);
    // An empty place between the two ends.
    let both = five_prime > 0 && five_prime < rows.len();
    let places = rows.len() + usize::from(both);
    let wide = (right - left) / places.max(1) as f64;
    let x = |row: usize| {
        let place = row + usize::from(both && row >= five_prime);
        left + (place as f64 + 0.5) * wide
    };
    grid(&mut items, &axis, left, right, y);
    value_labels(&mut items, &axis, left, "Frequency", y);
    // Every second position if they are close.
    let every = if wide < 18.0 { 2 } else { 1 };
    let ticks: Vec<(f64, String)> = (0..rows.len())
        .map(|row| {
            let position = if row < five_prime {
                (row + 1) as i64
            } else {
                row as i64 - rows.len() as i64
            };
            (row, position)
        })
        .filter(|(_, position)| (position.abs() - 1) % every == 0)
        .map(|(row, position)| (x(row), position.to_string()))
        .collect();
    let name = "Position from the 5' end, and from the 3' end below 0";
    bottom_labels(&mut items, base, &ticks, name, left, right);

    let mut legend = 24.0;
    for (index, (name, colour, rows)) in kinds.iter().enumerate() {
        items.push(Item::Line {
            x1: legend,
            y1: 75.5,
            x2: legend + 16.0,
            y2: 75.5,
            stroke: *colour,
            width: 2.0,
            round: true,
        });
        items.push(text(
            legend + 22.0,
            80.0,
            12.0,
            false,
            SECONDARY_INK,
            Anchor::Start,
            name,
        ));
        legend += 22.0 + pdf::text_width(name, 12.0, false) + 20.0;

        let mut runs = vec![Vec::new()];
        // The three bars of a position side by side.
        let beside = (index as f64 - 1.0) * (wide / 4.0).min(6.0);
        for (row, prediction) in rows.iter().enumerate() {
            let at = x(row) + beside;
            items.push(Item::Line {
                x1: at,
                y1: y(prediction.lower),
                x2: at,
                y2: y(prediction.upper),
                stroke: *colour,
                width: 2.0,
                round: true,
            });
            items.push(Item::Curve {
                runs: vec![vec![(at, y(prediction.mean))]],
                stroke: *colour,
                width: 3.0,
                name: format!("{name}: predicted"),
            });
            if row == five_prime {
                runs.push(Vec::new());
            }
            match prediction.observed {
                Some(value) => runs.last_mut().expect("a run").push((x(row), y(value))),
                None => runs.push(Vec::new()),
            }
        }
        runs.retain(|run| !run.is_empty());
        if !runs.is_empty() {
            items.push(Item::Curve {
                runs,
                stroke: *colour,
                width: 1.0,
                name: format!("{name}: in the data"),
            });
        }
    }
    items.push(text(
        left,
        DAMAGE_TOP - 14.0,
        12.0,
        false,
        INK,
        Anchor::Start,
        "Lines: the data. Bars: central 95% of reads from the model, with their mean",
    ));
    Drawing {
        width: WIDTH,
        height: HEIGHT,
        title: title.to_owned(),
        description: format!(
            "Frequencies of C>T, G>A and the other substitutions at {} positions, in the data and \
             as the model predicts them, on a scale from 0 to {}.",
            rows.len(),
            axis.top_text()
        ),
        items,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rows(n: usize) -> Vec<Predictions> {
        let at = |mean: f64, observed| Prediction {
            observed,
            mean,
            lower: mean * 0.9,
            upper: mean * 1.1,
        };
        (0..n)
            .map(|i| Predictions {
                c_to_t: at(0.4 / (i + 1) as f64, Some(0.39 / (i + 1) as f64)),
                // Not in the data at one position.
                g_to_a: at(0.01, (i != 1).then_some(0.012)),
                others: at(0.002, Some(0.002)),
            })
            .collect()
    }

    fn curves(drawing: &Drawing, wanted: &str) -> Vec<Vec<Vec<(f64, f64)>>> {
        drawing
            .items
            .iter()
            .filter_map(|item| match item {
                Item::Curve { runs, name, .. } if name == wanted => Some(runs.clone()),
                _ => None,
            })
            .collect()
    }

    #[test]
    fn the_ends_are_apart_and_gaps_stay_open() {
        let drawing = predictive("T", "S", &rows(6), 3);
        let lengths = |name: &str| -> Vec<usize> {
            let lines = curves(&drawing, name);
            assert_eq!(lines.len(), 1, "{name}");
            lines[0].iter().map(Vec::len).collect()
        };
        assert_eq!(lengths("C>T: in the data"), [3, 3]);
        assert_eq!(lengths("G>A: in the data"), [1, 1, 3]);
        assert_eq!(curves(&drawing, "C>T: predicted").len(), 6);
        let line = &curves(&drawing, "C>T: in the data")[0];
        let step = line[0][1].0 - line[0][0].0;
        assert!((line[1][0].0 - line[0][2].0 - 2.0 * step).abs() < 1e-9);
        // The higher the frequency, the higher in the picture.
        assert!(line[0][0].1 < line[0][1].1);
        let svg = drawing.svg();
        // From left to right.
        let places = [">1<", ">2<", ">3<", ">-3<", ">-2<", ">-1<"].map(|label| svg.find(label));
        assert!(
            places.iter().all(Option::is_some) && places.is_sorted(),
            "{places:?}"
        );
    }

    #[test]
    fn any_number_of_positions_can_be_drawn() {
        for (n, five_prime) in [(0, 0), (1, 1), (12, 12), (12, 0), (200, 100)] {
            let svg = predictive("T", "S", &rows(n), five_prime).svg();
            assert!(!svg.contains("NaN") && !svg.contains("inf"), "{n}");
        }
    }
}
