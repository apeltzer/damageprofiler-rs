//! The pages of the summary of several species that `legacy` writes with
//! `-s` or `-sf` and more than one name: an overview of every reference
//! sequence, then a page for each with four of its plots.

use super::drawing::{Anchor, Drawing, Item};
use super::{BASELINE, INK, SECONDARY_INK, grouped, percent, reads_text, text};

/// The width of a page: two plots side by side.
const WIDTH: f64 = 1440.0;
/// The size of a plot on a page.
const PLOT_WIDTH: f64 = 720.0;
const PLOT_HEIGHT: f64 = 420.0;
/// The room above the plots of a reference sequence.
const HEADER: f64 = 80.0;
/// The height of every page.
const HEIGHT: f64 = HEADER + 2.0 * PLOT_HEIGHT;
/// Where the rows of the overview begin, how far apart they are, and how
/// many fit on a page.
const FIRST_ROW: f64 = 214.0;
const ROW: f64 = 24.0;
const ROWS_PER_PAGE: usize = 28;
/// The left margin.
const MARGIN: f64 = 40.0;

/// One reference sequence of the summary.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Row {
    /// Its name as it was given.
    pub(crate) name: String,
    /// The reads used on it.
    pub(crate) used: u64,
    /// The records of the input.
    pub(crate) records: u64,
    /// The `C>T` frequency at the first base of the 5' end, if a `C` was
    /// there.
    pub(crate) c_to_t: Option<f64>,
    /// The `G>A` frequency at the first base of the 3' end, if a `G` was
    /// there.
    pub(crate) g_to_a: Option<f64>,
}

impl Row {
    /// "1,197 reads used, 12.1 % of 9,892 records".
    fn used_text(&self) -> String {
        let used = reads_text(self.used);
        if self.records == 0 {
            format!("{used} used")
        } else {
            format!(
                "{used} used, {} % of {} records",
                percent(self.used, self.records),
                grouped(self.records)
            )
        }
    }
}

/// A frequency with three decimals, or a dash.
fn frequency(value: Option<f64>) -> String {
    value.map_or_else(|| "-".to_owned(), |value| format!("{value:.3}"))
}

/// The pages of the overview: a title, and a row for each reference
/// sequence in the order of the list, as many pages as the rows need.
pub(crate) fn overview(sample: &str, rows: &[Row]) -> Vec<Drawing> {
    let pages = rows.len().div_ceil(ROWS_PER_PAGE).max(1);
    (0..pages)
        .map(|page| {
            let mut items = vec![
                text(
                    MARGIN,
                    70.0,
                    28.0,
                    true,
                    INK,
                    Anchor::Start,
                    "Summary of damage patterns",
                ),
                text(MARGIN, 104.0, 18.0, false, INK, Anchor::Start, sample),
                text(
                    MARGIN,
                    134.0,
                    14.0,
                    false,
                    SECONDARY_INK,
                    Anchor::Start,
                    &if pages == 1 {
                        format!(
                            "{} reference sequences, each with a page of plots after this one",
                            rows.len()
                        )
                    } else {
                        format!(
                            "{} reference sequences, each with a page of plots after these {pages}; \
                             page {} of the list",
                            rows.len(),
                            page + 1
                        )
                    },
                ),
            ];
            let header = FIRST_ROW - ROW - 6.0;
            for (x, anchor, label) in [
                (230.0, Anchor::End, "Reads used"),
                (400.0, Anchor::End, "Of the records"),
                (620.0, Anchor::End, "C>T, first base at the 5' end"),
                (860.0, Anchor::End, "G>A, last base at the 3' end"),
                (900.0, Anchor::Start, "Reference sequence"),
            ] {
                items.push(text(x, header, 13.0, true, INK, anchor, label));
            }
            items.push(Item::Line {
                x1: MARGIN,
                y1: header + 9.0,
                x2: WIDTH - MARGIN,
                y2: header + 9.0,
                stroke: BASELINE,
                width: 1.0,
                round: false,
            });
            for (index, row) in rows
                .iter()
                .skip(page * ROWS_PER_PAGE)
                .take(ROWS_PER_PAGE)
                .enumerate()
            {
                let y = FIRST_ROW + ROW * index as f64;
                let share = if row.records == 0 {
                    "-".to_owned()
                } else {
                    format!("{} %", percent(row.used, row.records))
                };
                for (x, anchor, content) in [
                    (230.0, Anchor::End, grouped(row.used)),
                    (400.0, Anchor::End, share),
                    (620.0, Anchor::End, frequency(row.c_to_t)),
                    (860.0, Anchor::End, frequency(row.g_to_a)),
                    (900.0, Anchor::Start, row.name.clone()),
                ] {
                    items.push(text(x, y, 13.0, false, INK, anchor, &content));
                }
            }
            Drawing::page(
                WIDTH,
                HEIGHT,
                format!("Summary of damage patterns, {sample}"),
                items,
                &[],
            )
        })
        .collect()
}

/// The page of one reference sequence: its name and reads, and the damage
/// at the 5' end, at the 3' end, the edit distances and the read lengths,
/// in the places that DamageProfiler 1.1 gives them.
pub(crate) fn page(
    row: &Row,
    five_prime: &Drawing,
    three_prime: &Drawing,
    distances: &Drawing,
    lengths: &Drawing,
) -> Drawing {
    let items = vec![
        text(
            MARGIN,
            44.0,
            22.0,
            true,
            INK,
            Anchor::Start,
            &format!("Results for {}", row.name),
        ),
        text(
            MARGIN,
            68.0,
            14.0,
            false,
            SECONDARY_INK,
            Anchor::Start,
            &row.used_text(),
        ),
    ];
    Drawing::page(
        WIDTH,
        HEIGHT,
        format!("Results for {}", row.name),
        items,
        &[
            (five_prime, 0.0, HEADER),
            (three_prime, PLOT_WIDTH, HEADER),
            (distances, 0.0, HEADER + PLOT_HEIGHT),
            (lengths, PLOT_WIDTH, HEADER + PLOT_HEIGHT),
        ],
    )
}
