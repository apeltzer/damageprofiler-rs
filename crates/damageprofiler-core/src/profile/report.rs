//! `report.html`: one page with the main numbers and the plots of all reads
//! and of each group, to be opened in a browser.
//!
//! The page is a single file. Its styles, its plots and a short script are
//! part of it, and it loads nothing. The plots are those of `plots/`, drawn
//! by the same code; the plots of the groups wait in `<template>` elements
//! until the script shows them, and without the script the page shows all
//! reads. The page is also well-formed XML, so that it can be read with an
//! XML parser, and like every other file it holds no date.

use std::collections::BTreeSet;
use std::fmt::Write as _;

use super::{
    EXCLUDED_FLAGS, PlotOptions, ProfileReport, ProfileStratum, SkipReason, drawings, frequency,
};
use crate::counts::{End, Symbol};
use crate::plot::{escape, grouped, percent};
use crate::statistics::Summary;
use crate::strata::Stratum;
use crate::tally::Tally;

/// The name of the report file.
pub const REPORT: &str = "report.html";

/// The groups that the table of the report lists at most: those with the
/// most reads, in the order of the tables.
pub const MOST_GROUPS_LISTED: usize = 1000;

/// The groups whose plots are part of the report at most: those with the
/// most reads. Their plots take 25 to 30 kB each.
pub const MOST_GROUPS_DRAWN: usize = 100;

const STYLE: &str = include_str!("report.css");
const SCRIPT: &str = include_str!("report.js");

/// The flags of [`EXCLUDED_FLAGS`], in its order, as the report names them.
const FLAG_LABELS: [&str; 5] = [
    "unmapped",
    "secondary alignments",
    "supplementary alignments",
    "failing quality checks",
    "duplicates",
];

/// The reasons of [`SkipReason::ALL`], in its order, as the report names
/// them.
const SKIP_LABELS: [&str; 3] = [
    "no usable MD tag and no reference",
    "alignment past the end of its reference sequence",
    "mapped but not on a reference sequence of the header",
];

// A label for each flag and each reason.
const _: () = assert!(FLAG_LABELS.len() == EXCLUDED_FLAGS.len());
const _: () = assert!(SKIP_LABELS.len() == SkipReason::ALL.len());

/// A frequency with `places` decimals, or a dash.
fn decimals(value: Option<f64>, places: usize) -> String {
    value.map_or_else(|| "–".to_owned(), |value| format!("{value:.places$}"))
}

/// A number as the script sorts by it, or nothing.
fn sort_value(value: Option<f64>) -> String {
    value.map_or_else(String::new, |value| format!("{value}"))
}

/// A length with one decimal, without `.0`.
fn length_text(value: Option<f64>) -> String {
    value.map_or_else(
        || "–".to_owned(),
        |value| {
            let text = format!("{value:.1}");
            text.strip_suffix(".0").unwrap_or(&text).to_owned()
        },
    )
}

/// What a group of the page shows of itself.
struct Numbers {
    reads: u64,
    c_to_t: Option<f64>,
    g_to_a: Option<f64>,
    mean: Option<f64>,
    median: Option<f64>,
}

impl Numbers {
    fn of(tally: &Tally) -> Self {
        let lengths = Summary::of(tally.lengths.iter());
        Self {
            reads: tally.reads,
            c_to_t: frequency(&tally.counts, End::Five, 0, Symbol::C, Symbol::T),
            g_to_a: frequency(&tally.counts, End::Three, 0, Symbol::G, Symbol::A),
            mean: lengths.map(|lengths| lengths.mean),
            median: lengths.map(|lengths| lengths.median),
        }
    }
}

/// The counters of a group at full size, one group at a time.
fn full(stratum: &ProfileStratum) -> std::borrow::Cow<'_, Tally> {
    match &stratum.counts {
        Stratum::Full(tally) => std::borrow::Cow::Borrowed(tally),
        Stratum::Small(tally) => std::borrow::Cow::Owned(tally.to_full()),
        Stratum::Mid(tally) => std::borrow::Cow::Owned(tally.to_full()),
    }
}

impl ProfileReport<'_> {
    /// `report.html`: the numbers and plots of all reads, a table of the
    /// groups, and what happened to the records of the input. The plots are
    /// drawn as [`ProfileReport::plots`] draws them, with `options`; those
    /// of a group are titled with its name.
    pub fn html(&self, options: &PlotOptions) -> String {
        let profile = self.profile;
        let written: Vec<&ProfileStratum> = self.written_strata().collect();
        let mut most: Vec<usize> = (0..written.len()).collect();
        // A stable sort: groups of as many reads stay in the order of the
        // tables.
        most.sort_by_key(|&index| std::cmp::Reverse(written[index].counts.reads()));
        let listed: BTreeSet<usize> = most.iter().take(MOST_GROUPS_LISTED).copied().collect();
        let drawn: BTreeSet<usize> = most.iter().take(MOST_GROUPS_DRAWN).copied().collect();
        let used = profile.tally.reads;

        let mut page = String::new();
        let title = escape(options.title);
        let _ = write!(
            page,
            "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\"/>\n\
             <meta name=\"viewport\" content=\"width=device-width, initial-scale=1\"/>\n\
             <meta name=\"generator\" content=\"damageprofiler-rs {version}\"/>\n\
             <title>{title} · damageprofiler-rs</title>\n\
             <style>/*<![CDATA[*/\n{STYLE}/*]]>*/</style>\n</head>\n<body>\n<header>\n\
             <p class=\"tool\">damageprofiler-rs {version}</p>\n<h1>{title}</h1>\n\
             <p class=\"input\">Damage profile of <code>{input}</code>",
            version = escape(self.version),
            input = escape(self.input),
        );
        if let Some(reference) = self.reference {
            let _ = write!(
                page,
                ", reference bases from <code>{}</code>",
                escape(reference)
            );
        }
        page.push_str(
            "</p>\n</header>\n<main>\n<section id=\"view\" aria-label=\"Numbers and plots\">\n",
        );
        let records_note = format!("of {} records", grouped(profile.records));
        self.view(
            &mut page,
            "All reads",
            "",
            &profile.tally,
            &records_note,
            options.title,
            options,
        );
        page.push_str("</section>\n");

        // The views of the groups, to be put in place of the one above.
        let mut templates = String::new();
        if !profile.by.is_empty() {
            let keys: Vec<&str> = profile.by.keys().iter().map(|key| key.name()).collect();
            let mut rows = String::new();
            row(
                &mut rows,
                Some(0),
                "all",
                &Numbers::of(&profile.tally),
                used,
            );
            for (index, stratum) in written.iter().enumerate() {
                if !listed.contains(&index) {
                    continue;
                }
                let tally = full(stratum);
                let numbers = Numbers::of(&tally);
                let id = index + 1;
                if drawn.contains(&index) {
                    // Not `view-{id}`, the address of the view: a browser that finds an
                    // element of that id scrolls to it and may take the focus away
                    // from the heading that the script gives it.
                    let _ = writeln!(templates, "<template id=\"template-{id}\">");
                    let described: Vec<String> = profile
                        .by
                        .keys()
                        .iter()
                        .zip(&stratum.values)
                        .map(|(key, value)| format!("{}: {}", key.name(), escape(value)))
                        .collect();
                    self.view(
                        &mut templates,
                        &escape(&stratum.name),
                        &described.join("; "),
                        &tally,
                        &format!(
                            "{} % of the reads used",
                            percent(numbers.reads, used.max(1))
                        ),
                        &format!("{}, {}", options.title, stratum.name),
                        options,
                    );
                    templates.push_str("</template>\n");
                }
                row(
                    &mut rows,
                    drawn.contains(&index).then_some(id),
                    &stratum.name,
                    &numbers,
                    used,
                );
            }
            let _ = write!(
                page,
                "<section id=\"groups-section\" aria-labelledby=\"groups-heading\">\n\
                 <h2 id=\"groups-heading\">Groups</h2>\n<p>Reads grouped by {}: {} groups, {} of them with \
                 at least {} {} in the tables.",
                keys.join(", "),
                grouped(profile.strata.len() as u64),
                grouped(written.len() as u64),
                grouped(self.min_reads_per_stratum),
                if self.min_reads_per_stratum == 1 {
                    "read"
                } else {
                    "reads"
                },
            );
            if listed.len() < written.len() {
                let _ = write!(
                    page,
                    " The {} with the most reads are listed here; <code>strata.tsv</code> lists all.",
                    grouped(listed.len() as u64)
                );
            }
            if drawn.len() < listed.len() {
                let _ = write!(
                    page,
                    " The plots of the {} with the most reads are part of this page.",
                    grouped(drawn.len() as u64)
                );
            }
            let _ = write!(
                page,
                " Choose a group to see its numbers and plots above.</p>\n\
                 <p id=\"filter-row\" hidden=\"hidden\"><label for=\"filter\">Filter by name</label> \
                 <input id=\"filter\" type=\"search\" autocomplete=\"off\"/></p>\n\
                 <table id=\"groups\">\n<thead>\n<tr>\
                 <th scope=\"col\" data-type=\"text\"><button type=\"button\">Group</button></th>\
                 <th scope=\"col\" data-type=\"number\"><button type=\"button\">Reads</button></th>\
                 <th scope=\"col\" data-type=\"number\"><button type=\"button\">Share of reads used</button></th>\
                 <th scope=\"col\" data-type=\"number\"><button type=\"button\">C&gt;T, first 5′ base</button></th>\
                 <th scope=\"col\" data-type=\"number\"><button type=\"button\">G&gt;A, last 3′ base</button></th>\
                 <th scope=\"col\" data-type=\"number\"><button type=\"button\">Mean length</button></th>\
                 <th scope=\"col\" data-type=\"number\"><button type=\"button\">Median length</button></th>\
                 </tr>\n</thead>\n<tbody>\n{rows}</tbody>\n</table>\n</section>\n"
            );
        }

        self.run(&mut page);
        let _ = write!(
            page,
            "</main>\n<footer>\n<p>Written by damageprofiler-rs {} with <code>profile</code>. The numbers of all \
             reads and of every group in the tables are in <code>damageprofiler-rs.json</code> and in the \
             tables of this folder.</p>\n</footer>\n{templates}<script>//<![CDATA[\n{SCRIPT}//]]></script>\n\
             </body>\n</html>\n",
            escape(self.version)
        );
        page
    }

    /// The numbers and plots of all reads or of a group, under a heading
    /// that is already escaped.
    #[allow(clippy::too_many_arguments)]
    fn view(
        &self,
        out: &mut String,
        heading: &str,
        keys: &str,
        tally: &Tally,
        reads_note: &str,
        title: &str,
        options: &PlotOptions,
    ) {
        let numbers = Numbers::of(tally);
        let _ = writeln!(out, "<h2 tabindex=\"-1\">{heading}</h2>");
        if !keys.is_empty() {
            let _ = writeln!(out, "<p class=\"keys\">{keys}</p>");
        }
        let tile = |out: &mut String, label: &str, value: &str, note: &str| {
            let _ = write!(
                out,
                "<div class=\"tile\"><p class=\"label\">{label}</p><p class=\"value\">{value}</p>"
            );
            if !note.is_empty() {
                let _ = write!(out, "<p class=\"note\">{note}</p>");
            }
            out.push_str("</div>\n");
        };
        out.push_str("<div class=\"tiles\">\n");
        tile(out, "Reads used", &grouped(numbers.reads), reads_note);
        tile(
            out,
            "C&gt;T, first base at the 5′ end",
            &decimals(numbers.c_to_t, 3),
            "frequency",
        );
        tile(
            out,
            "G&gt;A, last base at the 3′ end",
            &decimals(numbers.g_to_a, 3),
            "frequency",
        );
        tile(
            out,
            "Median length",
            &length_text(numbers.median),
            &numbers.mean.map_or_else(String::new, |mean| {
                format!("mean {}", length_text(Some(mean)))
            }),
        );
        out.push_str("</div>\n");

        let [damage, lengths, distances] = drawings(tally, title, options);
        let _ = write!(
            out,
            "<figure class=\"plot damage\">\n{}</figure>\n<div class=\"pair\">\n\
             <figure class=\"plot\">\n{}</figure>\n<figure class=\"plot\">\n{}</figure>\n</div>\n",
            damage.svg_with_ids("damage-"),
            lengths.svg_with_ids("lengths-"),
            distances.svg_with_ids("distances-"),
        );

        // The numbers of the two damage curves, for those who cannot see the
        // plot and those who want the digits.
        let positions = options.positions.min(tally.counts.window());
        out.push_str(
            "<details>\n<summary>The C&gt;T and G&gt;A frequencies as a table</summary>\n\
             <table class=\"damage-table\">\n<thead>\n<tr><th scope=\"col\">Position</th>\
             <th scope=\"col\">C&gt;T from the 5′ end</th><th scope=\"col\">G&gt;A from the 5′ end</th>\
             <th scope=\"col\">C&gt;T from the 3′ end</th><th scope=\"col\">G&gt;A from the 3′ end</th></tr>\n\
             </thead>\n<tbody>\n",
        );
        for position in 0..positions {
            let _ = write!(out, "<tr><th scope=\"row\">{}</th>", position + 1);
            for end in [End::Five, End::Three] {
                for (reference, read) in [(Symbol::C, Symbol::T), (Symbol::G, Symbol::A)] {
                    let _ = write!(
                        out,
                        "<td>{}</td>",
                        decimals(frequency(&tally.counts, end, position, reference, read), 4)
                    );
                }
            }
            out.push_str("</tr>\n");
        }
        out.push_str("</tbody>\n</table>\n</details>\n");
    }

    /// What happened to the records of the input, and the settings.
    fn run(&self, out: &mut String) {
        let profile = self.profile;
        let line = |out: &mut String, label: &str, value: &str| {
            let _ = writeln!(
                out,
                "<tr><th scope=\"row\">{label}</th><td>{value}</td></tr>"
            );
        };
        out.push_str(
            "<section id=\"run\" aria-labelledby=\"run-heading\">\n<h2 id=\"run-heading\">The records \
             of the input</h2>\n<table class=\"run\">\n<tbody>\n",
        );
        line(
            out,
            if self.stopped_at_max_reads() {
                "Records read, until the number of reads asked for was reached"
            } else {
                "Records read"
            },
            &grouped(profile.records),
        );
        if self.sampling.subsample.is_some() {
            line(
                out,
                "Not in the random share",
                &grouped(profile.not_sampled),
            );
        }
        for (label, count) in FLAG_LABELS.iter().zip(profile.filtered) {
            line(out, &format!("Left out: {label}"), &grouped(count));
        }
        for (label, count) in SKIP_LABELS.iter().zip(profile.skipped) {
            line(out, &format!("Skipped: {label}"), &grouped(count));
        }
        line(out, "Reads used", &grouped(profile.used()));
        line(
            out,
            "Of those, reads with an unusable MD tag whose bases came from the reference",
            &grouped(profile.md_replaced),
        );
        out.push_str("</tbody>\n</table>\n<h3>Settings</h3>\n<table class=\"run\">\n<tbody>\n");
        line(
            out,
            "Positions counted from each end",
            &grouped(u64::from(self.window())),
        );
        let keys: Vec<&str> = profile.by.keys().iter().map(|key| key.name()).collect();
        let by = if keys.is_empty() {
            "nothing".to_owned()
        } else {
            keys.join(", ")
        };
        line(out, "Reads grouped by", &by);
        if !keys.is_empty() {
            line(
                out,
                "Fewest reads of a group in the tables",
                &grouped(self.min_reads_per_stratum),
            );
        }
        if let Some(subsample) = self.sampling.subsample {
            line(
                out,
                "Random share of the reads",
                &format!("{}, seed {}", subsample.fraction(), subsample.seed()),
            );
        }
        if let Some(most) = self.sampling.max_reads {
            line(out, "Reads at most", &grouped(most.get()));
        }
        if let Some(chosen) = self.selection {
            if let Some(references) = chosen.selection.references() {
                let names: Vec<String> = references
                    .iter()
                    .map(|&id| escape(&chosen.names[id as usize]))
                    .collect();
                line(out, "Reads on the reference sequences", &names.join(", "));
            }
            if let Some((regions, positions)) = chosen.selection.regions() {
                let file = chosen
                    .regions
                    .map(|file| format!(" of <code>{}</code>", escape(file)))
                    .unwrap_or_default();
                line(
                    out,
                    "Reads overlapping the regions",
                    &format!(
                        "{} regions{file}, {} positions",
                        grouped(regions),
                        grouped(positions)
                    ),
                );
            }
        }
        out.push_str("</tbody>\n</table>\n</section>\n");
    }
}

/// A row of the table of groups: its name, linked to its view if it is
/// part of the page, and its numbers, each with the value the script sorts
/// by.
fn row(out: &mut String, view: Option<usize>, name: &str, numbers: &Numbers, used: u64) {
    let name = escape(name);
    match view {
        Some(view) => {
            let _ = write!(
                out,
                "<tr data-view=\"{view}\" data-name=\"{name}\"><th scope=\"row\"><a href=\"#view-{view}\">{name}</a></th>"
            );
        }
        None => {
            let _ = write!(
                out,
                "<tr data-name=\"{name}\"><th scope=\"row\">{name}</th>"
            );
        }
    }
    let reads = numbers.reads;
    let cells = [
        (reads.to_string(), grouped(reads)),
        (
            reads.to_string(),
            format!("{} %", percent(reads, used.max(1))),
        ),
        (sort_value(numbers.c_to_t), decimals(numbers.c_to_t, 3)),
        (sort_value(numbers.g_to_a), decimals(numbers.g_to_a, 3)),
        (sort_value(numbers.mean), length_text(numbers.mean)),
        (sort_value(numbers.median), length_text(numbers.median)),
    ];
    for (value, text) in cells {
        let _ = write!(out, "<td data-value=\"{value}\">{text}</td>");
    }
    out.push_str("</tr>\n");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_are_written_with_their_decimals() {
        assert_eq!(decimals(Some(0.25), 3), "0.250");
        assert_eq!(decimals(Some(0.12345), 4), "0.1235");
        assert_eq!(decimals(None, 3), "–");
        assert_eq!(length_text(Some(58.0)), "58");
        assert_eq!(length_text(Some(58.5)), "58.5");
        assert_eq!(length_text(Some(61.24)), "61.2");
        assert_eq!(length_text(None), "–");
        assert_eq!(sort_value(Some(0.5)), "0.5");
        assert_eq!(sort_value(None), "");
    }

    #[test]
    fn the_script_and_the_styles_fit_into_xml() {
        // Both are put into CDATA sections, which end at the first `]]>`.
        assert!(!SCRIPT.contains("]]>"));
        assert!(!STYLE.contains("]]>"));
        assert!(!SCRIPT.contains("</script"));
        assert!(!STYLE.contains("</style"));
    }
}
