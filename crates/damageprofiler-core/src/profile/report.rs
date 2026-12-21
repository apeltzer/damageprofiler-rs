//! `report.html`: one page with the main numbers and the plots of all reads
//! and of each group, to be opened in a browser.
//!
//! The page is a single file. Its styles, its plots and a short script are
//! part of it, and it loads nothing. The plots are those of `plots/`, drawn
//! by the same code; the plots of the groups wait in `<template>` elements
//! until the script shows them, and without the script the page shows all
//! reads. The page is also well-formed XML, so that it can be read with an
//! XML parser, and like every other file it holds no date.

use std::borrow::Cow;
use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::num::NonZero;

use super::{
    IdentityStats, PlotOptions, ProfileReport, ProfileStratum, SkipReason, drawings, frequency,
    mean,
};
use crate::counts::{End, Symbol};
use crate::filter::{self, DEFAULT_EXCLUDED, FLAGS, REASONS, ReadFilter, Reason};
use crate::library::{Library, Strandedness, Treatment};
use crate::pairs::Pairs;
use crate::pattern::Pattern;
use crate::plot::{escape, grouped, percent};
use crate::sampling::Subsample;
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

/// The flags of [`FLAGS`], in its order, as the report names the reads
/// that have them.
const FLAG_LABELS: [&str; 12] = [
    "unmapped",
    "secondary alignments",
    "supplementary alignments",
    "failing quality checks",
    "duplicates",
    "paired reads",
    "properly paired reads",
    "reads whose mate is unmapped",
    "reads on the reverse strand",
    "reads whose mate is on the reverse strand",
    "first reads of a pair",
    "last reads of a pair",
];

/// The reasons of [`SkipReason::ALL`], in its order, as the report names
/// them.
const SKIP_LABELS: [&str; 3] = [
    "no usable MD tag and no reference",
    "alignment past the end of its reference sequence",
    "mapped but not on a reference sequence of the header",
];

// A label for each flag and each reason.
const _: () = assert!(FLAG_LABELS.len() == FLAGS.len());
const _: () = assert!(SKIP_LABELS.len() == SkipReason::ALL.len());

/// A frequency with `places` decimals, or a dash.
fn decimals(value: Option<f64>, places: usize) -> String {
    value.map_or_else(|| "–".to_owned(), |value| format!("{value:.places$}"))
}

/// The kind of library that the damage of `tally` shows, and where it is
/// not `library`, what shows it.
fn pattern_html(out: &mut String, tally: &Tally, library: Library) {
    let pattern = Pattern::of(&tally.counts);
    let strandedness = match pattern.strandedness {
        Some(Strandedness::Double) => "double-stranded",
        Some(Strandedness::Single) => "single-stranded",
        None => "strandedness not clear",
    };
    let treatment = match pattern.treatment {
        Some(Treatment::None) => "untreated",
        Some(Treatment::Half) => "UDG-half",
        Some(Treatment::Full) => "full UDG",
        None => "treatment not clear",
    };
    let disagreements = pattern.disagreements(library);
    let verdict = if !disagreements.is_empty() {
        " Not what the reads were counted as:"
    } else if pattern.strandedness.is_some() || pattern.treatment.is_some() {
        " It fits what the reads were counted as."
    } else {
        ""
    };
    let _ = writeln!(
        out,
        "<p class=\"pattern\">Kind of library that the damage shows: {strandedness}, \
         {treatment}.{verdict}</p>"
    );
    if !disagreements.is_empty() {
        out.push_str("<ul class=\"pattern-notes\">\n");
        for sentence in disagreements {
            let mut letters = sentence.chars();
            let capital: String = letters
                .next()
                .into_iter()
                .flat_map(char::to_uppercase)
                .collect();
            let _ = writeln!(out, "<li>{}.</li>", escape(&(capital + letters.as_str())));
        }
        out.push_str("</ul>\n");
    }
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
    /// The damage of the library at the first base of the 5' end.
    five: Option<f64>,
    /// The damage of the library at the last base of the 3' end.
    three: Option<f64>,
    mean: Option<f64>,
    median: Option<f64>,
    /// The mean edit distance.
    distance: Option<f64>,
    /// The mean identity in percent, if identities were counted.
    identity: Option<f64>,
}

impl Numbers {
    fn of(tally: &Tally, library: Library, identities: bool) -> Self {
        let lengths = Summary::of(tally.lengths.iter());
        Self {
            reads: tally.reads,
            five: library.frequency(&tally.counts, End::Five, 0),
            three: library.frequency(&tally.counts, End::Three, 0),
            mean: lengths.map(|lengths| lengths.mean),
            median: lengths.map(|lengths| lengths.median),
            distance: mean(&tally.edit_distances),
            identity: identities
                .then(|| IdentityStats::of(&tally.divergences).map(|stats| stats.mean))
                .flatten(),
        }
    }
}

/// An identity in percent with one decimal, or a dash.
fn identity_text(value: Option<f64>) -> String {
    value.map_or_else(|| "–".to_owned(), |value| format!("{value:.1} %"))
}

/// The substitution that shows the damage of `library` at `end`, as HTML,
/// with the contexts that are counted at the first base of the end, or at
/// every position of the window if `first` is false: `C&gt;T`, `C&gt;T in
/// CpG`.
fn damage_html(library: Library, end: End, first: bool) -> String {
    let (reference, read) = library.substitution(end);
    let context = match library.treatment {
        Treatment::None => "",
        Treatment::Half if first => "",
        Treatment::Half => " in CpG beyond the first base",
        Treatment::Full => " in CpG",
    };
    format!("{}&gt;{}{context}", reference.to_char(), read.to_char())
}

/// The counters of a group at full size, one group at a time.
fn full(stratum: &ProfileStratum) -> Cow<'_, Tally> {
    match &stratum.counts {
        Stratum::Full(tally) => Cow::Borrowed(tally),
        Stratum::Small(tally) => Cow::Owned(tally.to_full()),
        Stratum::Mid(tally) => Cow::Owned(tally.to_full()),
    }
}

/// A group that has rows in the tables, as the report lists it.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Group<'a> {
    /// Its name in the tables.
    pub(crate) name: &'a str,
    /// Its value for each key, as the tables write it.
    pub(crate) values: &'a [String],
    /// Its reads.
    pub(crate) reads: u64,
}

/// What the report shows: the facts of a run and its counters, taken from
/// the run itself or from its summary file.
#[derive(Clone, Debug)]
pub(crate) struct Page<'a> {
    /// The version of the program that counted.
    pub(crate) version: &'a str,
    /// The version of the program that draws the page, if it is another.
    pub(crate) drawn_by: Option<&'a str>,
    /// The input as it was named on the command line.
    pub(crate) input: &'a str,
    /// The reference file as it was named on the command line.
    pub(crate) reference: Option<&'a str>,
    /// Positions counted from each end.
    pub(crate) window: u32,
    /// The names of the keys of `--by`, empty without it.
    pub(crate) by: Vec<&'static str>,
    /// The fewest reads of a group in the tables.
    pub(crate) min_reads_per_stratum: u64,
    /// Groups counted, also those too small for the tables.
    pub(crate) strata_counted: u64,
    /// Records read.
    pub(crate) records: u64,
    /// Whether counting stopped at `--max-reads`.
    pub(crate) stopped_at_max_reads: bool,
    /// Records outside the random share.
    pub(crate) not_sampled: u64,
    /// Which reads and bases were counted.
    pub(crate) filter: ReadFilter,
    /// Reads left out for each reason, in the order of [`Reason::ALL`].
    pub(crate) filtered: [u64; REASONS],
    /// Reads skipped for each reason, in the order of [`SkipReason::ALL`].
    pub(crate) skipped: [u64; 3],
    /// Reads whose bases came from the reference.
    pub(crate) md_replaced: u64,
    /// Reads whose `MD` tag gave other bases than the reference.
    pub(crate) md_differs: u64,
    /// The random share of `--subsample`.
    pub(crate) subsample: Option<Subsample>,
    /// The reads at most of `--max-reads`.
    pub(crate) max_reads: Option<u64>,
    /// The reference sequences of `--references`.
    pub(crate) references: Option<Vec<&'a str>>,
    /// The file of `--regions`, its regions and their positions.
    pub(crate) regions: Option<(Option<&'a str>, u64, u64)>,
    /// The kind of library, which says which counts show its damage.
    pub(crate) library: Library,
    /// How the reads of pairs were counted.
    pub(crate) pairs: Pairs,
    /// The first and the last reads of pairs counted as one end of their
    /// fragment.
    pub(crate) mates: [u64; 2],
    /// The file of `--mask-bed`, its stretches and their positions.
    pub(crate) mask: Option<(Option<&'a str>, u64, u64)>,
    /// Reads used with a masked reference base under them.
    pub(crate) masked: u64,
    /// Whether the identities of the reads were counted; a summary file
    /// older than format 1.5 does not have them.
    pub(crate) identities: bool,
    /// The counters of all reads.
    pub(crate) all: &'a Tally,
    /// The groups in the tables, in their order.
    pub(crate) groups: Vec<Group<'a>>,
}

impl ProfileReport<'_> {
    /// `report.html`: the numbers and plots of all reads, a table of the
    /// groups, and what happened to the records of the input. The plots are
    /// drawn as [`ProfileReport::plots`] draws them, with `options`; those
    /// of a group are titled with its name.
    pub fn html(&self, options: &PlotOptions) -> String {
        let profile = self.profile;
        let written: Vec<&ProfileStratum> = self.written_strata().collect();
        let page = Page {
            version: self.version,
            drawn_by: None,
            input: self.input,
            reference: self.reference,
            window: self.window(),
            by: profile.by.keys().iter().map(|key| key.name()).collect(),
            min_reads_per_stratum: self.min_reads_per_stratum,
            strata_counted: profile.strata.len() as u64,
            records: profile.records,
            stopped_at_max_reads: self.stopped_at_max_reads(),
            not_sampled: profile.not_sampled,
            filter: profile.filter,
            filtered: profile.filtered,
            skipped: profile.skipped,
            md_replaced: profile.md_replaced,
            md_differs: profile.md_differs,
            subsample: self.sampling.subsample,
            max_reads: self.sampling.max_reads.map(NonZero::get),
            references: self.selection.and_then(|chosen| {
                let ids = chosen.selection.references()?;
                Some(
                    ids.iter()
                        .map(|&id| chosen.names[id as usize].as_str())
                        .collect(),
                )
            }),
            regions: self.selection.and_then(|chosen| {
                let (regions, positions) = chosen.selection.regions()?;
                Some((chosen.regions, regions, positions))
            }),
            library: self.library,
            pairs: profile.pairs,
            mates: profile.mates,
            mask: profile
                .mask
                .map(|(regions, positions)| (self.mask, regions, positions)),
            masked: profile.masked,
            identities: true,
            all: &profile.tally,
            groups: written
                .iter()
                .map(|stratum| Group {
                    name: &stratum.name,
                    values: &stratum.values,
                    reads: stratum.counts.reads(),
                })
                .collect(),
        };
        page.html(options, |index| full(written[index]))
    }
}

impl Page<'_> {
    /// The page, with the plots drawn with `options`. `tally_of` gives the
    /// counters of a group by its place in [`Page::groups`]; it is asked for
    /// one group at a time.
    pub(crate) fn html<'t>(
        &self,
        options: &PlotOptions,
        tally_of: impl Fn(usize) -> Cow<'t, Tally>,
    ) -> String {
        let mut most: Vec<usize> = (0..self.groups.len()).collect();
        // A stable sort: groups of as many reads stay in the order of the
        // tables.
        most.sort_by_key(|&index| std::cmp::Reverse(self.groups[index].reads));
        let listed: BTreeSet<usize> = most.iter().take(MOST_GROUPS_LISTED).copied().collect();
        let drawn: BTreeSet<usize> = most.iter().take(MOST_GROUPS_DRAWN).copied().collect();
        let used = self.all.reads;

        let mut page = String::new();
        let title = escape(options.title);
        let _ = write!(
            page,
            "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\"/>\n\
             <meta name=\"viewport\" content=\"width=device-width, initial-scale=1\"/>\n\
             <meta name=\"generator\" content=\"damageprofiler-rs {generator}\"/>\n\
             <title>{title} · damageprofiler-rs</title>\n\
             <style>/*<![CDATA[*/\n{STYLE}/*]]>*/</style>\n</head>\n<body>\n<header>\n\
             <p class=\"tool\">damageprofiler-rs {version}</p>\n<h1>{title}</h1>\n\
             <p class=\"input\">Damage profile of <code>{input}</code>",
            version = escape(self.version),
            generator = escape(self.drawn_by.unwrap_or(self.version)),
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
        let records_note = format!("of {} records", grouped(self.records));
        self.view(
            &mut page,
            "All reads",
            "",
            self.all,
            &records_note,
            options.title,
            options,
        );
        page.push_str("</section>\n");

        // The views of the groups, to be put in place of the one above.
        let mut templates = String::new();
        if !self.by.is_empty() {
            let keys = &self.by;
            let mut rows = String::new();
            row(
                &mut rows,
                Some(0),
                "all",
                &Numbers::of(self.all, self.library, self.identities),
                used,
            );
            for (index, group) in self.groups.iter().enumerate() {
                if !listed.contains(&index) {
                    continue;
                }
                let tally = tally_of(index);
                let numbers = Numbers::of(&tally, self.library, self.identities);
                let id = index + 1;
                if drawn.contains(&index) {
                    // Not `view-{id}`, the address of the view: a browser that finds an
                    // element of that id scrolls to it and may take the focus away
                    // from the heading that the script gives it.
                    let _ = writeln!(templates, "<template id=\"template-{id}\">");
                    let described: Vec<String> = keys
                        .iter()
                        .zip(group.values)
                        .map(|(key, value)| format!("{key}: {}", escape(value)))
                        .collect();
                    self.view(
                        &mut templates,
                        &escape(group.name),
                        &described.join("; "),
                        &tally,
                        &format!(
                            "{} % of the reads used",
                            percent(numbers.reads, used.max(1))
                        ),
                        &format!("{}, {}", options.title, group.name),
                        options,
                    );
                    templates.push_str("</template>\n");
                }
                row(
                    &mut rows,
                    drawn.contains(&index).then_some(id),
                    group.name,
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
                grouped(self.strata_counted),
                grouped(self.groups.len() as u64),
                grouped(self.min_reads_per_stratum),
                if self.min_reads_per_stratum == 1 {
                    "read"
                } else {
                    "reads"
                },
            );
            if listed.len() < self.groups.len() {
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
                 <th scope=\"col\" data-type=\"number\"><button type=\"button\">{five}, first 5′ base</button></th>\
                 <th scope=\"col\" data-type=\"number\"><button type=\"button\">{three}, last 3′ base</button></th>\
                 <th scope=\"col\" data-type=\"number\"><button type=\"button\">Mean length</button></th>\
                 <th scope=\"col\" data-type=\"number\"><button type=\"button\">Median length</button></th>\
                 <th scope=\"col\" data-type=\"number\"><button type=\"button\">Mean edit distance</button></th>\
                 <th scope=\"col\" data-type=\"number\"><button type=\"button\">Mean identity</button></th>\
                 </tr>\n</thead>\n<tbody>\n{rows}</tbody>\n</table>\n</section>\n",
                five = damage_html(self.library, End::Five, true),
                three = damage_html(self.library, End::Three, true),
            );
        }

        self.run(&mut page);
        let written = match self.drawn_by {
            None => format!(
                "Written by damageprofiler-rs {} with <code>profile</code>",
                escape(self.version)
            ),
            Some(drawn_by) => format!(
                "Counted by damageprofiler-rs {} with <code>profile</code>, drawn by damageprofiler-rs {} \
                 with <code>report</code>",
                escape(self.version),
                escape(drawn_by)
            ),
        };
        let _ = write!(
            page,
            "</main>\n<footer>\n<p>{written}. The numbers of all reads and of every group in the tables are \
             in <code>damageprofiler-rs.json</code> and the tables written with it.</p>\n</footer>\n\
             {templates}<script>//<![CDATA[\n{SCRIPT}//]]></script>\n</body>\n</html>\n",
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
        let numbers = Numbers::of(tally, self.library, self.identities);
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
            &format!(
                "{}, first base at the 5′ end",
                damage_html(self.library, End::Five, true)
            ),
            &decimals(numbers.five, 3),
            "frequency",
        );
        tile(
            out,
            &format!(
                "{}, last base at the 3′ end",
                damage_html(self.library, End::Three, true)
            ),
            &decimals(numbers.three, 3),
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
        tile(
            out,
            "Mean edit distance",
            &decimals(numbers.distance, 2),
            &numbers.identity.map_or_else(String::new, |identity| {
                format!("mean identity {}", identity_text(Some(identity)))
            }),
        );
        out.push_str("</div>\n");
        pattern_html(out, tally, self.library);

        let [damage, lengths, distances, identities] = drawings(tally, title, options);
        let _ = write!(
            out,
            "<figure class=\"plot damage\">\n{}</figure>\n<div class=\"pair\">\n\
             <figure class=\"plot\">\n{}</figure>\n<figure class=\"plot\">\n{}</figure>\n",
            damage.svg_with_ids("damage-"),
            lengths.svg_with_ids("lengths-"),
            distances.svg_with_ids("distances-"),
        );
        if self.identities {
            let _ = write!(
                out,
                "<figure class=\"plot\">\n{}</figure>\n",
                identities.svg_with_ids("identities-"),
            );
        }
        out.push_str("</div>\n");

        // The numbers of the two damage curves, for those who cannot see the
        // plot and those who want the digits. After UDG treatment, the
        // damage of the library has columns of its own: it is not in the
        // curves of every context.
        let positions = options.positions.min(tally.counts.window());
        let treated = self.library.treatment != Treatment::None;
        out.push_str(
            "<details>\n<summary>The C&gt;T and G&gt;A frequencies as a table</summary>\n\
             <table class=\"damage-table\">\n<thead>\n<tr><th scope=\"col\">Position</th>\
             <th scope=\"col\">C&gt;T from the 5′ end</th><th scope=\"col\">G&gt;A from the 5′ end</th>\
             <th scope=\"col\">C&gt;T from the 3′ end</th><th scope=\"col\">G&gt;A from the 3′ end</th>",
        );
        if treated {
            for (end, name) in [(End::Five, "5′"), (End::Three, "3′")] {
                let _ = write!(
                    out,
                    "<th scope=\"col\">{} from the {name} end</th>",
                    damage_html(self.library, end, false)
                );
            }
        }
        out.push_str("</tr>\n</thead>\n<tbody>\n");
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
            if treated {
                for end in [End::Five, End::Three] {
                    let _ = write!(
                        out,
                        "<td>{}</td>",
                        decimals(self.library.frequency(&tally.counts, end, position), 4)
                    );
                }
            }
            out.push_str("</tr>\n");
        }
        out.push_str("</tbody>\n</table>\n</details>\n");
    }

    /// What happened to the records of the input, and the settings.
    fn run(&self, out: &mut String) {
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
            if self.stopped_at_max_reads {
                "Records read, until the number of reads asked for was reached"
            } else {
                "Records read"
            },
            &grouped(self.records),
        );
        if self.subsample.is_some() {
            line(out, "Not in the random share", &grouped(self.not_sampled));
        }
        for (reason, count) in Reason::ALL.into_iter().zip(self.filtered) {
            if self.filter.checks(reason) {
                line(
                    out,
                    &format!("Left out: {}", reason_label(&self.filter, reason)),
                    &grouped(count),
                );
            }
        }
        for (label, count) in SKIP_LABELS.iter().zip(self.skipped) {
            line(out, &format!("Skipped: {label}"), &grouped(count));
        }
        line(out, "Reads used", &grouped(self.all.reads));
        line(
            out,
            "Of those, reads with an unusable MD tag whose bases came from the reference",
            &grouped(self.md_replaced),
        );
        if self.md_differs > 0 {
            line(
                out,
                "Of those, reads whose MD tag gives other bases than the reference; the reference's were counted",
                &grouped(self.md_differs),
            );
        }
        if self.mates != [0, 0] {
            line(
                out,
                "Of those, first reads of pairs, counted as the 5′ end of their fragment",
                &grouped(self.mates[0]),
            );
            line(
                out,
                "Of those, last reads of pairs, counted as the 3′ end of their fragment",
                &grouped(self.mates[1]),
            );
        }
        if self.mask.is_some() {
            line(
                out,
                "Of those, reads with a masked reference base under them",
                &grouped(self.masked),
            );
        }
        out.push_str("</tbody>\n</table>\n<h3>Settings</h3>\n<table class=\"run\">\n<tbody>\n");
        line(
            out,
            "Positions counted from each end",
            &grouped(u64::from(self.window)),
        );
        let by = if self.by.is_empty() {
            "nothing".to_owned()
        } else {
            self.by.join(", ")
        };
        if self.library.strandedness == Strandedness::Single {
            line(
                out,
                "Library",
                "single-stranded: damage shows as C&gt;T at both ends",
            );
        }
        match self.library.treatment {
            Treatment::None => {}
            Treatment::Half => line(
                out,
                "Treated with UDG",
                "half: damage counted in CpG context, and at the first and the last base in any",
            ),
            Treatment::Full => line(
                out,
                "Treated with UDG",
                "full: damage counted in CpG context only",
            ),
        }
        if self.pairs == Pairs::Reads {
            line(
                out,
                "Reads of pairs",
                "each counted as a molecule of its own, with both ends and its own length",
            );
        }
        line(out, "Reads grouped by", &by);
        if !self.by.is_empty() {
            line(
                out,
                "Fewest reads of a group in the tables",
                &grouped(self.min_reads_per_stratum),
            );
        }
        if let Some(subsample) = self.subsample {
            line(
                out,
                "Random share of the reads",
                &format!("{}, seed {}", subsample.fraction(), subsample.seed()),
            );
        }
        if let Some(most) = self.max_reads {
            line(out, "Reads at most", &grouped(most));
        }
        let filter = &self.filter;
        if filter.excluded_flags != DEFAULT_EXCLUDED {
            line(
                out,
                "Reads with one of these flags left out",
                &filter::flag_names(filter.excluded_flags).join(", "),
            );
        }
        if filter.required_flags != 0 {
            line(
                out,
                "Reads without all of these flags left out",
                &filter::flag_names(filter.required_flags).join(", "),
            );
        }
        if filter.min_mapping_quality > 0 {
            line(
                out,
                "Lowest mapping quality",
                &filter.min_mapping_quality.to_string(),
            );
        }
        if filter.only_merged {
            line(
                out,
                "Only merged reads",
                "names that begin with <code>M_</code> or <code>MT_</code>",
            );
        }
        if filter.min_length.is_some() || filter.max_length.is_some() {
            line(out, "Lengths of the reads", &lengths_text(filter));
        }
        if filter.min_base_quality > 0 {
            line(
                out,
                "Lowest base quality",
                &filter.min_base_quality.to_string(),
            );
        }
        if let Some(references) = &self.references {
            let names: Vec<String> = references.iter().map(|name| escape(name)).collect();
            line(out, "Reads on the reference sequences", &names.join(", "));
        }
        if let Some((file, regions, positions)) = self.regions {
            let file = file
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
        if let Some((file, regions, positions)) = self.mask {
            let file = file
                .map(|file| format!(" of <code>{}</code>", escape(file)))
                .unwrap_or_default();
            line(
                out,
                "Reference bases taken as N",
                &format!(
                    "{} regions{file}, {} positions",
                    grouped(regions),
                    grouped(positions)
                ),
            );
        }
        out.push_str("</tbody>\n</table>\n</section>\n");
    }
}

/// The lengths that a filter lets through, in words.
fn lengths_text(filter: &ReadFilter) -> String {
    match (filter.min_length, filter.max_length) {
        (Some(min), Some(max)) => format!("{min} to {max}"),
        (Some(min), None) => format!("{min} or more"),
        (None, Some(max)) => format!("{max} or less"),
        (None, None) => "any".to_owned(),
    }
}

/// What the report calls the reads that a reason left out.
fn reason_label(filter: &ReadFilter, reason: Reason) -> String {
    match reason {
        Reason::Flag(index) => FLAG_LABELS[index].to_owned(),
        Reason::WithoutRequiredFlags => format!(
            "without all of {}",
            filter::flag_names(filter.required_flags).join(", ")
        ),
        Reason::MappingQuality => format!("mapping quality below {}", filter.min_mapping_quality),
        Reason::NotMerged => "not merged".to_owned(),
        Reason::Length => format!("length other than {}", lengths_text(filter)),
        Reason::NoBaseQualities => "no base qualities".to_owned(),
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
        (sort_value(numbers.five), decimals(numbers.five, 3)),
        (sort_value(numbers.three), decimals(numbers.three, 3)),
        (sort_value(numbers.mean), length_text(numbers.mean)),
        (sort_value(numbers.median), length_text(numbers.median)),
        (sort_value(numbers.distance), decimals(numbers.distance, 2)),
        (
            sort_value(numbers.identity),
            identity_text(numbers.identity),
        ),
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
