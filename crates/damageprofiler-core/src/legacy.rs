//! The output files of DamageProfiler 1.1, byte for byte.
//!
//! [`LegacyReport`] turns a [`Tally`] filled through the
//! [`Dp11View`] into the nine text files and
//! `dmgprof.json` of the Java tool. The files reproduce its layout, its number
//! formats and its defects, so that a `diff -r` against the Java output is
//! empty:
//!
//! * `misincorporation.txt` lacks a tab in three of its four blocks (D-02).
//! * `editDistance.txt` says 0 for every distance and lists the distances in
//!   the order of a Java hash map (D-01).
//! * The summary statistics in `dmgprof.json` are those of
//!   [`dp11_summary`] (D-03).
//! * Inserted `T` is never counted, and on the reverse strand inserted `C`,
//!   `G` and `T` are missing from the 5' frequencies (D-05).
//!
//! Plots, PDF files and the log are not written.
//!
//! `tests/legacy_files_against_java.rs` compares every file with the stored
//! output of the Java tool.

use std::collections::HashMap;
use std::collections::hash_map::Entry;
use std::fmt::Write as _;
use std::fs;
use std::io;
use std::path::Path;

use crate::counts::{End, Symbol};
use crate::histogram::Histogram;
use crate::java_format::{double_to_string, format_6f, plain_string};
use crate::java_hash::{JavaHashMap, double_hash_code, integer_hash_code};
use crate::plot::{self, Curve, DamagePlot, Drawing, Ends, Kind, Panel, Style};
use crate::pool::{self, Counter, Stop, Threads};
use crate::record::{Record, Strand};
use crate::reference::ReferenceProvider;
use crate::resolve::{Origin, ReferenceResolver, ResolveError};
use crate::source::{Header, ReadError, RecordSource};
use crate::statistics::{FirstSeen, Summary, dp11_summary};
use crate::strata::{Groups, Local, Shared, Stratum, Sum};
use crate::tally::Tally;
use crate::view::{AlignmentView, Dp11View, WalkError};

/// The files [`LegacyReport::write_to`] writes.
pub const FILES: [&str; 10] = [
    "lgdistribution.txt",
    "3pGtoA_freq.txt",
    "5pCtoT_freq.txt",
    "misincorporation.txt",
    "DNA_composition_sample.txt",
    "DNA_comp_genome.txt",
    "5p_freq_misincorporations.txt",
    "3p_freq_misincorporations.txt",
    "dmgprof.json",
    "editDistance.txt",
];

/// The four blocks of the per-position tables, in file order.
const BLOCKS: [(End, Strand); 4] = [
    (End::Three, Strand::Forward),
    (End::Three, Strand::Reverse),
    (End::Five, Strand::Forward),
    (End::Five, Strand::Reverse),
];

/// Reference base and read base of the substitution columns of
/// `misincorporation.txt`, in file order.
const MISINCORPORATION_COLUMNS: [(Symbol, Symbol); 12] = {
    use Symbol::{A, C, G, T};
    [
        (G, A),
        (C, T),
        (A, G),
        (T, C),
        (A, C),
        (A, T),
        (C, G),
        (C, A),
        (T, G),
        (T, A),
        (G, C),
        (G, T),
    ]
};

/// The same for the two frequency tables.
const FREQUENCY_COLUMNS: [(Symbol, Symbol); 12] = {
    use Symbol::{A, C, G, T};
    [
        (C, T),
        (G, A),
        (A, C),
        (A, G),
        (A, T),
        (C, A),
        (C, G),
        (G, C),
        (G, T),
        (T, A),
        (T, C),
        (T, G),
    ]
};

/// What the Java tool files under `->A`, `->T`, `->C`, `->G`. It never counts
/// an inserted `T`; the `->T` counter gets the columns where a gap faces a gap.
const INSERTED: [Symbol; 4] = [Symbol::A, Symbol::Gap, Symbol::C, Symbol::G];

/// How closely the files follow the Java tool (PLAN.md, OP-02).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Compat {
    /// As DamageProfiler 1.1 writes them, defects included.
    #[default]
    Java,
    /// The same files with the defects of the writers corrected:
    ///
    /// * `editDistance.txt` has the number of reads per distance, in ascending
    ///   order of distance (D-01);
    /// * `misincorporation.txt` has its tab in every row (D-02);
    /// * the summary statistics in `dmgprof.json` are those of the read
    ///   lengths (D-03), and its length tables are in ascending order (D-19).
    ///
    /// What is counted stays as the Java tool counts it (D-04 to D-10).
    Fixed,
}

/// Everything the legacy files are made of.
#[derive(Clone, Copy, Debug)]
pub struct LegacyReport<'a> {
    /// Counts from the `dp-1.1` view.
    pub tally: &'a Tally,
    /// The order in which read lengths were first seen.
    pub first_seen: &'a FirstSeen,
    /// Number of reads that passed the filters, including those that were
    /// skipped afterwards for want of a usable reference.
    pub used_reads: u64,
    /// The input file as it was named on the command line (`-i`). It goes into
    /// the file headers as it is, and its last path component is the sample
    /// name.
    pub input: &'a str,
    /// The `Chr` column: the name of the reference sequence if the reads that
    /// passed the filters are on exactly one, and empty otherwise.
    pub reference: &'a str,
    /// Number of positions in the frequency tables (`-t`, 25 by default).
    pub threshold: u32,
    /// The version the JSON file names: `1.1`.
    pub version: &'a str,
    /// Whether the defects of the Java tool's writers are reproduced.
    pub compat: Compat,
}

/// The last component of a path as Java's `input.split("/")` finds it:
/// trailing slashes do not count.
fn sample_name(input: &str) -> &str {
    input.trim_end_matches('/').rsplit('/').next().unwrap_or("")
}

/// A count as the Java tool prints its `double` counters.
fn double(count: u64) -> String {
    double_to_string(count as f64)
}

/// A quotient of two counts; zero when there is nothing to divide by.
fn ratio(count: u64, of: u64) -> f64 {
    if of == 0 {
        0.0
    } else {
        count as f64 / of as f64
    }
}

/// A string as Gson writes it with its default settings: quotes, backslashes
/// and control characters escaped, and also the characters that matter in HTML.
fn gson_string(text: &str) -> String {
    let mut out = String::with_capacity(text.len() + 2);
    out.push('"');
    for c in text.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\t' => out.push_str("\\t"),
            '\u{8}' => out.push_str("\\b"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\u{c}' => out.push_str("\\f"),
            '<' | '>' | '&' | '=' | '\'' | '\u{2028}' | '\u{2029}' => {
                write!(out, "\\u{:04x}", c as u32).expect("writing to a string");
            }
            c if c < ' ' => write!(out, "\\u{:04x}", c as u32).expect("writing to a string"),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

impl LegacyReport<'_> {
    /// The three lines most files start with.
    fn header(&self) -> String {
        format!(
            "# table produced by DamageProfiler\n# using mapped file {}\n# Sample ID: {}\n",
            self.input,
            sample_name(self.input)
        )
    }

    fn window(&self) -> u32 {
        self.tally.counts.window()
    }

    /// A count of both strands together.
    fn both(&self, end: End, position: u32, reference: Symbol, read: Symbol) -> u64 {
        let counts = &self.tally.counts;
        counts.get(end, Strand::Forward, position, reference, read)
            + counts.get(end, Strand::Reverse, position, reference, read)
    }

    /// How often a reference base occurred, both strands together.
    fn reference_both(&self, end: End, position: u32, base: Symbol) -> u64 {
        let counts = &self.tally.counts;
        counts.reference_total(end, Strand::Forward, position, base)
            + counts.reference_total(end, Strand::Reverse, position, base)
    }

    /// Frequency of a substitution among the occurrences of its reference base.
    fn substitution(&self, end: End, position: u32, from: Symbol, to: Symbol) -> f64 {
        ratio(
            self.both(end, position, from, to),
            self.reference_both(end, position, from),
        )
    }

    /// The `->ACGT` and `ACGT>-` columns: insertions and deletions per
    /// reference base at the position.
    fn indels(&self, end: End, position: u32) -> (f64, f64) {
        let counts = &self.tally.counts;
        let forward = |reference, read| counts.get(end, Strand::Forward, position, reference, read);
        let reverse = |reference, read| counts.get(end, Strand::Reverse, position, reference, read);
        let bases: u64 = Symbol::BASES
            .into_iter()
            .map(|base| self.reference_both(end, position, base))
            .sum();

        // In the order A, C, G, T, as the Java tool adds them up.
        let order = [Symbol::A, Symbol::C, Symbol::G, Symbol::T];
        let inserted = [INSERTED[0], INSERTED[2], INSERTED[3], INSERTED[1]];
        let mut insertions = 0.0;
        let mut deletions = 0.0;
        for (index, (base, read)) in order.into_iter().zip(inserted).enumerate() {
            // At the 5' end the Java tool adds the reverse strand's deletions of C, G
            // and T to the forward strand's insertions, where it means its insertions.
            let from_reverse = if end == End::Five && index > 0 {
                reverse(base, Symbol::Gap)
            } else {
                reverse(Symbol::Gap, read)
            };
            insertions += ratio(forward(Symbol::Gap, read) + from_reverse, bases);
            deletions += ratio(self.both(end, position, base, Symbol::Gap), bases);
        }
        (insertions, deletions)
    }

    /// `lgdistribution.txt`.
    pub fn length_distribution(&self) -> String {
        let mut out = self.header();
        out.push_str("# Std: strand of reads\nStd\tLength\tOccurrences\n");
        for (sign, strand) in [('+', Strand::Forward), ('-', Strand::Reverse)] {
            for (length, count) in self.tally.lengths(strand).iter() {
                writeln!(out, "{sign}\t{length}\t{count}").expect("writing to a string");
            }
        }
        out
    }

    /// `5pCtoT_freq.txt` or `3pGtoA_freq.txt`. The last line has no line feed.
    fn damage(&self, title: &str, end: End, from: Symbol, to: Symbol) -> String {
        let mut out = self.header();
        out.push_str(title);
        let rows: Vec<String> = self
            .curve(end, from, to)
            .into_iter()
            .enumerate()
            .map(|(index, value)| {
                format!(
                    "{}\t{}",
                    index + 1,
                    plain_string(value).unwrap_or_else(|| "NaN".into())
                )
            })
            .collect();
        out.push_str(&rows.join("\n"));
        out
    }

    /// A substitution frequency at the first `threshold` positions from an end.
    fn curve(&self, end: End, from: Symbol, to: Symbol) -> Vec<f64> {
        (0..self.threshold)
            .map(|position| self.substitution(end, position, from, to))
            .collect()
    }

    /// `5pCtoT_freq.txt`.
    pub fn five_prime_c_to_t(&self) -> String {
        self.damage("pos\t5pC>T\n", End::Five, Symbol::C, Symbol::T)
    }

    /// `3pGtoA_freq.txt`. Position 1 is the last base of the read.
    pub fn three_prime_g_to_a(&self) -> String {
        self.damage("pos\t3pG>A\n", End::Three, Symbol::G, Symbol::A)
    }

    /// One block row of the two per-position count tables up to the position.
    fn row_start(&self, end: End, strand: Strand, position: u32) -> String {
        format!(
            "{}\t{}\t{}\t{}",
            self.reference,
            if end == End::Three { "3p" } else { "5p" },
            if strand == Strand::Forward { '+' } else { '-' },
            position + 1
        )
    }

    /// `misincorporation.txt`. Counts are written as Java writes a `double`.
    pub fn misincorporation(&self) -> String {
        let mut out = self.header();
        out.push_str(
            "Chr\tEnd\tStd\tPos\tA\tC\tG\tT\tTotal\tG>A\tC>T\tA>G\tT>C\tA>C\tA>T\tC>G\tC>A\tT>G\tT>A\
             \tG>C\tG>T\tA>-\tT>-\tC>-\tG>-\t->A\t->T\t->C\t->G\tS\n",
        );
        if self.used_reads == 0 {
            return out;
        }
        let counts = &self.tally.counts;
        for (block, (end, strand)) in BLOCKS.into_iter().enumerate() {
            for position in 0..self.window() {
                out.push_str(&self.row_start(end, strand, position));
                let bases =
                    Symbol::BASES.map(|base| counts.reference_total(end, strand, position, base));
                for count in bases {
                    out.push('\t');
                    out.push_str(&double(count));
                }
                out.push('\t');
                out.push_str(&double(bases.iter().sum()));
                for (reference, read) in MISINCORPORATION_COLUMNS {
                    out.push('\t');
                    out.push_str(&double(counts.get(end, strand, position, reference, read)));
                }
                let deleted = [Symbol::A, Symbol::T, Symbol::C, Symbol::G];
                for (index, reference) in deleted.into_iter().enumerate() {
                    // The Java tool forgot this tab in all blocks but the first.
                    if index > 0 || block == 0 || self.compat == Compat::Fixed {
                        out.push('\t');
                    }
                    out.push_str(&double(counts.get(
                        end,
                        strand,
                        position,
                        reference,
                        Symbol::Gap,
                    )));
                }
                for read in INSERTED {
                    out.push('\t');
                    out.push_str(&double(counts.get(
                        end,
                        strand,
                        position,
                        Symbol::Gap,
                        read,
                    )));
                }
                // The S column is never counted.
                out.push_str("\t0.0\n");
            }
        }
        out
    }

    /// `DNA_composition_sample.txt`: the bases of the reads by position.
    pub fn dna_composition_sample(&self) -> String {
        let mut out = self.header();
        out.push_str("Chr\tEnd\tStd\tPos\tA\tC\tG\tT\tTotal\n");
        let counts = &self.tally.counts;
        for (end, strand) in BLOCKS {
            for position in 0..self.window() {
                out.push_str(&self.row_start(end, strand, position));
                let bases =
                    Symbol::BASES.map(|base| counts.read_total(end, strand, position, base));
                for count in bases {
                    write!(out, "\t{count}").expect("writing to a string");
                }
                writeln!(out, "\t{}", bases.iter().sum::<u64>()).expect("writing to a string");
            }
        }
        out
    }

    /// `DNA_comp_genome.txt`. Despite its name it holds the composition of the
    /// counted windows, of the reads and of the reference under them (D-09).
    pub fn dna_comp_genome(&self) -> String {
        let counts = &self.tally.counts;
        let composition = |of_reference: bool| -> String {
            let totals = Symbol::BASES.map(|base| {
                let mut total = 0u64;
                for (end, strand) in BLOCKS {
                    for position in 0..self.window() {
                        total += if of_reference {
                            counts.reference_total(end, strand, position, base)
                        } else {
                            counts.read_total(end, strand, position, base)
                        };
                    }
                }
                total
            });
            let all: u64 = totals.iter().sum();
            // Java divides also by zero, which gives NaN.
            let shares = totals.map(|total| double_to_string(total as f64 / all as f64));
            shares.join("\t")
        };
        format!(
            "{}DNA base frequencies Sample\nA\tC\tG\tT\n{}\n\nDNA base frequencies Reference\nA\tC\tG\tT\n{}\n",
            self.header(),
            composition(false),
            composition(true)
        )
    }

    /// `5p_freq_misincorporations.txt` or its 3' counterpart.
    fn frequencies(&self, end: End) -> String {
        let mut out = self.header();
        out.push_str(
            "Pos\tC>T\tG>A\tA>C\tA>G\tA>T\tC>A\tC>G\tG>C\tG>T\tT>A\tT>C\tT>G\t->ACGT\tACGT>-\n",
        );
        let positions: Vec<u32> = match end {
            End::Five => (0..self.threshold).collect(),
            End::Three => (0..self.threshold).rev().collect(),
        };
        for position in positions {
            write!(out, "{position}").expect("writing to a string");
            for (from, to) in FREQUENCY_COLUMNS {
                out.push('\t');
                out.push_str(&format_6f(self.substitution(end, position, from, to)));
            }
            let (insertions, deletions) = self.indels(end, position);
            writeln!(out, "\t{}\t{}", format_6f(insertions), format_6f(deletions))
                .expect("writing to a string");
        }
        out
    }

    /// `5p_freq_misincorporations.txt`: positions 0 upwards from the 5' end.
    pub fn five_prime_frequencies(&self) -> String {
        self.frequencies(End::Five)
    }

    /// `3p_freq_misincorporations.txt`: positions from the 3' end, the
    /// farthest first.
    pub fn three_prime_frequencies(&self) -> String {
        self.frequencies(End::Three)
    }

    /// The distances in the order of the rows of `editDistance.txt`, and
    /// whether that order is certain.
    ///
    /// The Java tool puts the distances into a `HashSet` made for as many
    /// elements as there are reads, and from there, as `Double`, into a
    /// `HashMap`.
    pub fn edit_distance_order(&self) -> (Vec<u32>, bool) {
        let distances = &self.tally.edit_distances;
        edit_distance_order(
            distances.total(),
            distances.iter().map(|(distance, _)| distance),
        )
    }

    /// `editDistance.txt`. Every distance has 0 occurrences: the Java tool looks
    /// a `Double` up in a list of `Integer` (D-01). With [`Compat::Fixed`] the
    /// rows are in ascending order and hold the number of reads.
    pub fn edit_distance(&self) -> String {
        let mut out = format!(
            "#Edit distances for file:{}\nEdit distance\tOccurrences\n",
            self.input
        );
        if self.compat == Compat::Fixed {
            for (distance, count) in self.tally.edit_distances.iter() {
                writeln!(out, "{}\t{count}", double_to_string(f64::from(distance)))
                    .expect("writing to a string");
            }
            return out;
        }
        for distance in self.edit_distance_order().0 {
            writeln!(out, "{}\t0", double_to_string(f64::from(distance)))
                .expect("writing to a string");
        }
        out
    }

    /// `dmgprof.json`, as Gson prints it: two spaces of indentation, keys in
    /// the order of Java hash maps, no line feed at the end.
    ///
    /// Without reads the Java tool does not get this far. The three summary
    /// statistics, which have no value then, are written as `0.0`.
    pub fn json(&self) -> String {
        let lengths = |strand: Strand| -> String {
            let histogram: &Histogram = self.tally.lengths(strand);
            // The Java tool fills these maps in ascending order of length and
            // prints them in the order of the hash map.
            let ordered: Vec<u32> = if self.compat == Compat::Fixed {
                histogram.iter().map(|(length, _)| length).collect()
            } else {
                let mut map = JavaHashMap::new();
                map.extend(
                    histogram
                        .iter()
                        .map(|(length, _)| (integer_hash_code(length as i32), length)),
                );
                map.keys().copied().collect()
            };
            let entries: Vec<String> = ordered
                .into_iter()
                .map(|length| format!("    \"{length}\": {}", histogram.count(length)))
                .collect();
            if entries.is_empty() {
                "{}".into()
            } else {
                format!("{{\n{}\n  }}", entries.join(",\n"))
            }
        };
        let array = |values: Vec<f64>| -> String {
            let values: Vec<String> = values
                .into_iter()
                .map(|value| format!("    {}", double_to_string(value)))
                .collect();
            if values.is_empty() {
                "[]".into()
            } else {
                format!("[\n{}\n  ]", values.join(",\n"))
            }
        };
        let (std_dev, median, mean) = if self.compat == Compat::Fixed {
            Summary::of(&self.tally.lengths).map_or((f64::NAN, f64::NAN, f64::NAN), |summary| {
                (summary.std_dev, summary.median, summary.mean)
            })
        } else {
            let summary = dp11_summary(&self.tally.lengths, self.first_seen);
            (summary.std_dev, summary.median, summary.mean)
        };
        let number = |value: f64| double_to_string(if value.is_nan() { 0.0 } else { value });
        format!(
            "{{\n  \"metadata\": {{\n    \"tool_name\": \"DamageProfiler\",\n    \"version\": {},\n    \
             \"sample_name\": {}\n  }},\n  \"lendist_fw\": {},\n  \"dmg_5p\": {},\n  \
             \"summary_stats\": {{\n    \"std\": {},\n    \"median\": {},\n    \"mean_readlength\": {}\n  }},\n  \
             \"dmg_3p\": {},\n  \"lendist_rv\": {}\n}}",
            gson_string(self.version),
            gson_string(sample_name(self.input)),
            lengths(Strand::Forward),
            array(self.curve(End::Five, Symbol::C, Symbol::T)),
            number(std_dev),
            number(median),
            number(mean),
            array(self.curve(End::Three, Symbol::G, Symbol::A)),
            lengths(Strand::Reverse),
        )
    }

    /// Whether the files are certain to have the Java tool's order of rows and
    /// its last digits of mean and standard deviation (D-19). They are not when
    /// the Java tool keeps the read lengths or the edit distances in a hash map
    /// with a slot that has become a tree. With [`Compat::Fixed`] nothing
    /// depends on that order.
    pub fn order_is_known(&self) -> bool {
        self.compat == Compat::Fixed
            || (dp11_summary(&self.tally.lengths, self.first_seen).order_is_known
                && self.edit_distance_order().1)
    }

    /// The content of one of the [`FILES`], or `None` for any other name.
    pub fn file(&self, name: &str) -> Option<String> {
        Some(match name {
            "lgdistribution.txt" => self.length_distribution(),
            "3pGtoA_freq.txt" => self.three_prime_g_to_a(),
            "5pCtoT_freq.txt" => self.five_prime_c_to_t(),
            "misincorporation.txt" => self.misincorporation(),
            "DNA_composition_sample.txt" => self.dna_composition_sample(),
            "DNA_comp_genome.txt" => self.dna_comp_genome(),
            "5p_freq_misincorporations.txt" => self.five_prime_frequencies(),
            "3p_freq_misincorporations.txt" => self.three_prime_frequencies(),
            "dmgprof.json" => self.json(),
            "editDistance.txt" => self.edit_distance(),
            _ => return None,
        })
    }

    /// Writes the ten files into an existing directory.
    pub fn write_to(&self, directory: &Path) -> io::Result<()> {
        for name in FILES {
            let content = self.file(name).expect("a name from the list");
            fs::write(directory.join(name), content)?;
        }
        Ok(())
    }
}

/// The plot files of DamageProfiler 1.1, under its names.
pub const PLOT_FILES: [&str; 8] = [
    "DamagePlot.pdf",
    "DamagePlot_five_prime.svg",
    "DamagePlot_three_prime.svg",
    "Length_plot.pdf",
    "Length_plot_combined_data.svg",
    "Length_plot_forward_reverse_separated.svg",
    "edit_distance.pdf",
    "edit_distance.svg",
];

/// The plot options of DamageProfiler 1.1.
#[derive(Clone, Debug, PartialEq)]
pub struct PlotSettings {
    /// `-title`; unless given, the input file name without its extension.
    pub title: Option<String>,
    /// `-yaxis_dp_max`: the top of the frequency axis, 0.4 unless given; 0
    /// fits the axis to the frequencies.
    pub top: f64,
    /// The colours of `-color_c_t`, `-color_g_a`, `-color_insertions`,
    /// `-color_deletions` and `-color_other`, and `-sslib`, which draws
    /// `G>A` thin.
    pub style: Style,
}

impl Default for PlotSettings {
    fn default() -> Self {
        Self {
            title: None,
            top: 0.4,
            style: Style::DAMAGEPROFILER,
        }
    }
}

/// The title of the plots unless `-title` gives one: the file name of the
/// input without its last extension, or `standard input` for `-`.
pub fn default_title(input: &str) -> String {
    if input == "-" {
        return "standard input".to_owned();
    }
    let name = sample_name(input);
    match name.rsplit_once('.') {
        Some((stem, _)) if !stem.is_empty() => stem.to_owned(),
        _ => name.to_owned(),
    }
}

/// The plots of one set of output files, and their title.
struct Figures {
    title: String,
    both_ends: Drawing,
    five_prime: Drawing,
    three_prime: Drawing,
    combined: Drawing,
    separated: Drawing,
    distances: Drawing,
}

/// The name of the summary of several species: the file name of the input
/// followed by `_summary.pdf`, as DamageProfiler 1.1 names it.
pub fn summary_name(input: &str) -> String {
    format!("{}_summary.pdf", sample_name(input))
}

/// One reference sequence of the summary of several species: its numbers
/// for the overview, and its page.
#[derive(Clone, Debug)]
pub struct SummaryPage {
    row: plot::summary::Row,
    page: Drawing,
}

/// The summary of several species, `<input>_summary.pdf`: an overview of
/// the reference sequences in the order of `pages`, then the page of each.
pub fn summary_pdf(input: &str, pages: &[SummaryPage]) -> Vec<u8> {
    let sample = sample_name(input);
    let rows: Vec<plot::summary::Row> = pages.iter().map(|page| page.row.clone()).collect();
    let overview = plot::summary::overview(sample, &rows);
    let drawings: Vec<&Drawing> = overview
        .iter()
        .chain(pages.iter().map(|page| &page.page))
        .collect();
    plot::pdf(&format!("Summary of damage patterns, {sample}"), &drawings)
}

impl LegacyReport<'_> {
    /// The eight plot files of [`PLOT_FILES`], in that order, for reads out
    /// of `records` records and, with `-s` or `-sf`, on `species`.
    ///
    /// The curves are the numbers of `5p_freq_misincorporations.txt` and
    /// `3p_freq_misincorporations.txt`, before they are rounded: `C>T`,
    /// `G>A`, the other ten substitutions, and the columns `->ACGT` and
    /// `ACGT>-` as insertions and deletions. The lengths are those of
    /// `lgdistribution.txt`, the edit distances those of the reads.
    pub fn plots(
        &self,
        settings: &PlotSettings,
        records: u64,
        species: Option<&str>,
    ) -> Vec<(&'static str, Vec<u8>)> {
        let figures = self.figures(settings, records, species);
        let title = &figures.title;
        vec![
            (PLOT_FILES[0], plot::pdf(title, &[&figures.both_ends])),
            (PLOT_FILES[1], figures.five_prime.svg().into_bytes()),
            (PLOT_FILES[2], figures.three_prime.svg().into_bytes()),
            (
                PLOT_FILES[3],
                plot::pdf(title, &[&figures.combined, &figures.separated]),
            ),
            (PLOT_FILES[4], figures.combined.svg().into_bytes()),
            (PLOT_FILES[5], figures.separated.svg().into_bytes()),
            (PLOT_FILES[6], plot::pdf(title, &[&figures.distances])),
            (PLOT_FILES[7], figures.distances.svg().into_bytes()),
        ]
    }

    /// The page of `species` in the summary of several species, with the
    /// plots of its folder: the damage at the 5' end and at the 3' end, the
    /// edit distances and the read lengths of both strands, and its numbers
    /// for the overview.
    pub fn summary_page(
        &self,
        settings: &PlotSettings,
        records: u64,
        species: &str,
    ) -> SummaryPage {
        let figures = self.figures(settings, records, Some(species));
        let first = |end: End, from: Symbol, to: Symbol| {
            (self.reference_both(end, 0, from) > 0).then(|| self.substitution(end, 0, from, to))
        };
        let row = plot::summary::Row {
            name: species.to_owned(),
            used: self.used_reads,
            records,
            c_to_t: first(End::Five, Symbol::C, Symbol::T),
            g_to_a: first(End::Three, Symbol::G, Symbol::A),
        };
        let page = plot::summary::page(
            &row,
            &figures.five_prime,
            &figures.three_prime,
            &figures.distances,
            &figures.combined,
        );
        SummaryPage { row, page }
    }

    /// The plots of [`LegacyReport::plots`].
    fn figures(&self, settings: &PlotSettings, records: u64, species: Option<&str>) -> Figures {
        let title = settings
            .title
            .clone()
            .unwrap_or_else(|| default_title(self.input));
        let used = plot::reads_text(self.used_reads);
        let on = species
            .map(|name| format!(" on {name}"))
            .unwrap_or_default();
        let subtitle = if records == 0 {
            format!("{used}{on} used")
        } else {
            format!(
                "{used}{on} used, {} % of {} records",
                plot::percent(self.used_reads, records),
                plot::grouped(records)
            )
        };

        let positions = self.threshold.min(self.window());
        let curves = |end: End| -> Vec<Curve> {
            let values = |value: &dyn Fn(u32) -> f64| -> Vec<Option<f64>> {
                (0..positions)
                    .map(|position| Some(value(position)))
                    .collect()
            };
            let mut curves: Vec<Curve> = FREQUENCY_COLUMNS
                .into_iter()
                .map(|(from, to)| Curve {
                    name: format!("{}>{}", from.to_char(), to.to_char()),
                    kind: match (from, to) {
                        (Symbol::C, Symbol::T) => Kind::CToT,
                        (Symbol::G, Symbol::A) => Kind::GToA,
                        _ => Kind::Other,
                    },
                    values: values(&|position| self.substitution(end, position, from, to)),
                })
                .collect();
            curves.push(Curve {
                name: "insertions".to_owned(),
                kind: Kind::Insertions,
                values: values(&|position| self.indels(end, position).0),
            });
            curves.push(Curve {
                name: "deletions".to_owned(),
                kind: Kind::Deletions,
                values: values(&|position| self.indels(end, position).1),
            });
            curves
        };
        let damage = |ends| DamagePlot {
            title: title.clone(),
            subtitle: subtitle.clone(),
            positions: positions as usize,
            top: (settings.top > 0.0).then_some(settings.top),
            ends,
            style: settings.style,
            five_prime: curves(End::Five),
            three_prime: curves(End::Three),
        };

        let strand =
            |strand: Strand| -> Vec<(u32, u64)> { self.tally.lengths(strand).iter().collect() };
        let mut both = std::collections::BTreeMap::new();
        for (length, count) in strand(Strand::Forward)
            .into_iter()
            .chain(strand(Strand::Reverse))
        {
            *both.entry(length).or_insert(0) += count;
        }
        let lengths = |panels: Vec<Panel>| plot::Histogram {
            title: title.clone(),
            subtitle: Some(subtitle.clone()),
            what: "Read lengths".to_owned(),
            axis: "Read length".to_owned(),
            panels,
        };
        let combined = lengths(vec![Panel {
            name: None,
            bins: both.into_iter().collect(),
        }]);
        let separated = lengths(vec![
            Panel {
                name: Some("+ strand".to_owned()),
                bins: strand(Strand::Forward),
            },
            Panel {
                name: Some("- strand".to_owned()),
                bins: strand(Strand::Reverse),
            },
        ]);
        let distances = plot::Histogram {
            title: title.clone(),
            subtitle: Some(subtitle.clone()),
            what: "Edit distances".to_owned(),
            axis: "Edit distance".to_owned(),
            panels: vec![Panel {
                name: None,
                bins: self.tally.edit_distances.iter().collect(),
            }],
        };

        Figures {
            both_ends: damage(Ends::Both).drawing(),
            five_prime: damage(Ends::Five).drawing(),
            three_prime: damage(Ends::Three).drawing(),
            combined: combined.drawing(),
            separated: separated.drawing(),
            distances: distances.drawing(),
            title,
        }
    }
}

/// What was counted for one set of output files: all reads, or the reads on one
/// reference sequence (`-s`, `-sf`).
#[derive(Clone, Debug)]
pub struct LegacyCounts {
    /// The reference name the reads were restricted to, if any. The Java tool
    /// calls it a species and writes its files into a directory of this name.
    pub species: Option<String>,
    /// The counters.
    pub tally: Tally,
    /// The order in which read lengths were first seen.
    pub first_seen: FirstSeen,
    /// Reads that passed the filters, including the skipped ones.
    pub used_reads: u64,
    /// The `Chr` column: the reference name if those reads are on exactly one
    /// reference sequence, and empty otherwise.
    pub reference: String,
    /// Number of reads whose `MD` tag could not be used, so that one was
    /// computed from the reference instead. The skipped reads are among them.
    pub recomputed: u64,
    /// Number of reads left out because the reference gave no usable bases
    /// either.
    pub skipped: u64,
    /// The first skipped reads by name, at most [`EXAMPLES`]. All of them
    /// would be a list that grows with the input.
    pub skipped_examples: Vec<String>,
    /// Records of the input, every one of them: the plots give the used
    /// reads as a share of them, as the Java tool's do.
    pub records: u64,
    /// Reference sequences the used reads are on.
    references: Placement,
}

/// How many skipped reads are kept by name for the user to look at.
pub const EXAMPLES: usize = 10;

/// Whether the reads of a group are on one reference sequence, and on which.
/// That is all the `Chr` column needs; a list of the sequences would grow with
/// the number of sequences in the reference.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum Placement {
    /// No read yet.
    #[default]
    Nowhere,
    /// All reads on this one; `None` is a read that is not placed.
    One(Option<u32>),
    Several,
}

impl Placement {
    fn add(&mut self, reference: Option<u32>) {
        *self = match *self {
            Self::Nowhere => Self::One(reference),
            Self::One(only) if only == reference => return,
            _ => Self::Several,
        };
    }

    fn merge(&mut self, other: Self) {
        match other {
            Self::Nowhere => {}
            Self::One(reference) => self.add(reference),
            Self::Several => *self = Self::Several,
        }
    }
}

impl LegacyCounts {
    fn new(species: Option<String>) -> Self {
        Self {
            species,
            tally: Tally::dp11(),
            first_seen: FirstSeen::new(),
            used_reads: 0,
            reference: String::new(),
            recomputed: 0,
            skipped: 0,
            skipped_examples: Vec::new(),
            records: 0,
            references: Placement::Nowhere,
        }
    }

    /// The files for these counts.
    pub fn report<'a>(
        &'a self,
        input: &'a str,
        threshold: u32,
        version: &'a str,
        compat: Compat,
    ) -> LegacyReport<'a> {
        LegacyReport {
            tally: &self.tally,
            first_seen: &self.first_seen,
            used_reads: self.used_reads,
            input,
            reference: &self.reference,
            threshold,
            version,
            compat,
        }
    }
}

/// The order in which the Java tool writes the rows of `editDistance.txt`, and
/// whether it is certain, for `reads` reads that have the given distinct
/// `distances`, in ascending order.
///
/// The Java tool puts the sorted list of all distances, one per read, into a
/// `HashSet`, which gets room for as many elements as the list has, and from
/// there, as `Double`, into a `HashMap`. The number of reads therefore decides
/// how many slots the first table has. Only the slots that hold a distance are
/// stored here, so the memory does not grow with the number of reads.
pub fn edit_distance_order(
    reads: u64,
    distances: impl IntoIterator<Item = u32>,
) -> (Vec<u32>, bool) {
    let mut set = JavaHashMap::for_set_of(reads);
    set.extend(
        distances
            .into_iter()
            .map(|distance| (integer_hash_code(distance as i32), distance)),
    );
    let mut map = JavaHashMap::new();
    map.extend(
        set.keys()
            .map(|&distance| (double_hash_code(f64::from(distance)), distance)),
    );
    (
        map.keys().copied().collect(),
        set.order_is_known() && map.order_is_known(),
    )
}

/// Why a legacy run stops. The Java tool stops in the same places.
#[derive(Debug, thiserror::Error)]
pub enum LegacyError {
    /// The input could not be read.
    #[error(transparent)]
    Read(#[from] ReadError),
    /// A read has no usable `MD` tag and there is no reference to compute one.
    #[error("read {read}: {source}")]
    Reference {
        /// Name of the read.
        read: String,
        /// What is wrong.
        #[source]
        source: ResolveError,
    },
    /// A record contradicts itself.
    #[error("read {read}: {source}")]
    Record {
        /// Name of the read.
        read: String,
        /// What is wrong.
        #[source]
        source: WalkError,
    },
}

/// The sums of one group of reads, in whichever order the reads came.
struct Sums {
    tally: Stratum,
    used_reads: u64,
    recomputed: u64,
    skipped: u64,
    references: Placement,
}

impl Sums {
    fn new() -> Self {
        Self {
            tally: Stratum::Small(Box::new(Tally::dp11_small())),
            used_reads: 0,
            recomputed: 0,
            skipped: 0,
            references: Placement::Nowhere,
        }
    }
}

impl Sum for Sums {
    fn absorb(&mut self, other: Self) {
        self.tally.absorb(other.tally);
        self.used_reads += other.used_reads;
        self.recomputed += other.recomputed;
        self.skipped += other.skipped;
        self.references.merge(other.references);
    }

    fn bytes(&self) -> usize {
        size_of::<Self>() + self.tally.bytes()
    }
}

/// What a stretch of the input adds to a group and has to be joined in the
/// order of the input.
#[derive(Default)]
struct InOrder {
    first_seen: FirstSeen,
    /// The first skipped reads, at most [`EXAMPLES`].
    skipped: Vec<String>,
}

impl InOrder {
    /// Adds the stretch of input that follows this one.
    fn append(&mut self, later: Self) {
        self.first_seen.append(&later.first_seen);
        let room = EXAMPLES - self.skipped.len();
        self.skipped.extend(later.skipped.into_iter().take(room));
    }
}

/// No group.
const NONE: u32 = u32::MAX;

/// Which groups the reads of a reference sequence are counted in.
///
/// The Java tool compares the name of every read's reference sequence with the
/// one name it was given. With a list of names that would be as many
/// comparisons per read as the list is long; here the names are looked up
/// once, per reference sequence of the header.
enum Selection {
    /// No name was given: one group of all reads.
    All,
    /// One group per name.
    Named {
        /// Per reference sequence of the header, and last for the reads that
        /// are not placed: the first group its reads are counted in, or
        /// [`NONE`].
        first: Vec<u32>,
        /// Per group: the next group with the same name, or [`NONE`]. A name
        /// can be given more than once, and each time it gets its own files.
        next: Vec<u32>,
    },
}

impl Selection {
    fn new(header: &Header, species: Option<&[String]>) -> Self {
        let Some(names) = species else {
            return Self::All;
        };
        assert!(
            u32::try_from(names.len()).is_ok_and(|groups| groups < NONE),
            "more names than fit in 32 bits"
        );
        let mut heads: HashMap<&[u8], u32> = HashMap::with_capacity(names.len());
        let mut next = vec![NONE; names.len()];
        // From the last name to the first, so that the groups of one name are
        // gone through in the order they were given in.
        for (group, name) in names.iter().enumerate().rev() {
            let head = heads.entry(name.as_bytes()).or_insert(NONE);
            next[group] = *head;
            *head = group as u32;
        }
        let first_of = |name: &[u8]| heads.get(name).copied().unwrap_or(NONE);
        let mut first: Vec<u32> = header
            .references
            .iter()
            .map(|reference| first_of(&reference.name))
            .collect();
        // An unplaced read has the reference name `*` in htsjdk.
        first.push(first_of(b"*"));
        Self::Named { first, next }
    }

    /// The first group a read on this reference sequence is counted in.
    fn first(&self, reference_id: Option<u32>) -> u32 {
        match self {
            Self::All => 0,
            Self::Named { first, .. } => {
                let unplaced = first.len() - 1;
                let index = reference_id.map_or(unplaced, |id| (id as usize).min(unplaced));
                first[index]
            }
        }
    }

    /// The group after `group` that the same read is counted in.
    fn next(&self, group: u32) -> u32 {
        match self {
            Self::All => NONE,
            Self::Named { next, .. } => next[group as usize],
        }
    }
}

/// Counts for the legacy files on one thread.
struct LegacyCounter<'a> {
    resolver: ReferenceResolver<'a>,
    only_merged: bool,
    selection: &'a Selection,
    /// The groups this thread has seen reads of. A group with few reads takes
    /// little room, and a thread none for a group it sees no read of.
    sums: Local<'a, Sums>,
    /// Records this thread was given.
    records: u64,
}

/// The entry of `group` in what a batch adds in order, made if there is none.
/// Reads of a sorted input come in runs of one reference sequence, so the
/// entry is nearly always the last one.
fn in_order(ordered: &mut Vec<(u32, InOrder)>, group: u32) -> &mut InOrder {
    let at = ordered
        .iter()
        .rposition(|(index, _)| *index == group)
        .unwrap_or_else(|| {
            ordered.push((group, InOrder::default()));
            ordered.len() - 1
        });
    &mut ordered[at].1
}

impl Counter for LegacyCounter<'_> {
    /// Per group that the batch has a read of, in no particular order.
    type Ordered = Vec<(u32, InOrder)>;
    type Error = LegacyError;

    fn count(
        &mut self,
        record: &Record,
        ordered: &mut Vec<(u32, InOrder)>,
    ) -> Result<(), LegacyError> {
        self.records += 1;
        if record.flags.is_unmapped() || (self.only_merged && !record.name.starts_with(b"M_")) {
            return Ok(());
        }
        let mut group = self.selection.first(record.reference_id);
        while group != NONE {
            let ordered = in_order(ordered, group);
            let resolver = &mut self.resolver;
            self.sums.count(u64::from(group), Sums::new, |sums| {
                sums.used_reads += 1;
                sums.references.add(record.reference_id);
                let read = || record.to_string();
                match resolver.htsjdk(record) {
                    Ok((aligned, origin)) => {
                        if matches!(origin, Origin::ReferenceAfterMd(_)) {
                            sums.recomputed += 1;
                        }
                        // The form of the counters is looked at once per read,
                        // so that a column costs what it costs for one group.
                        let walked = match &mut sums.tally {
                            Stratum::Small(tally) => Dp11View.walk(
                                record,
                                &aligned,
                                &mut (&mut **tally, &mut ordered.first_seen),
                            ),
                            Stratum::Mid(tally) => Dp11View.walk(
                                record,
                                &aligned,
                                &mut (&mut **tally, &mut ordered.first_seen),
                            ),
                            Stratum::Full(tally) => Dp11View.walk(
                                record,
                                &aligned,
                                &mut (&mut **tally, &mut ordered.first_seen),
                            ),
                        };
                        sums.tally.settle();
                        walked.map_err(|source| LegacyError::Record {
                            read: read(),
                            source,
                        })
                    }
                    Err(ResolveError::Unusable { .. }) => {
                        sums.recomputed += 1;
                        sums.skipped += 1;
                        // No batch can add more to the list than the list takes.
                        if ordered.skipped.len() < EXAMPLES {
                            ordered.skipped.push(read());
                        }
                        Ok(())
                    }
                    Err(source) => Err(LegacyError::Reference {
                        read: read(),
                        source,
                    }),
                }
            })?;
            group = self.selection.next(group);
        }
        Ok(())
    }
}

/// The counts of a legacy run, one group after the other.
///
/// The groups come in the order of the names they were asked for with. Each is
/// given its full table of counters only when it is asked for, so that a long
/// list of names costs the room of the reads that were found for them, and not
/// that of a full table per name.
pub struct LegacyGroups {
    header: Header,
    names: std::vec::IntoIter<Option<String>>,
    next: u32,
    sums: Groups<Sums>,
    in_order: HashMap<u32, InOrder>,
    records: u64,
}

impl Iterator for LegacyGroups {
    type Item = LegacyCounts;

    fn next(&mut self) -> Option<LegacyCounts> {
        let mut group = LegacyCounts::new(self.names.next()?);
        group.records = self.records;
        let index = self.next;
        self.next += 1;
        if let Some(sums) = self.sums.remove(&u64::from(index)) {
            group.tally = sums.tally.into_full();
            group.used_reads = sums.used_reads;
            group.recomputed = sums.recomputed;
            group.skipped = sums.skipped;
            group.references = sums.references;
        }
        if let Some(in_order) = self.in_order.remove(&index) {
            group.first_seen = in_order.first_seen;
            group.skipped_examples = in_order.skipped;
        }
        if let Placement::One(id) = group.references {
            group.reference = self.header.reference(id).map_or_else(
                || "*".into(),
                |r| String::from_utf8_lossy(&r.name).into_owned(),
            );
        }
        Some(group)
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        self.names.size_hint()
    }
}

impl ExactSizeIterator for LegacyGroups {}

/// Counts the reads of `source` as DamageProfiler 1.1 counts them, on the
/// calling thread. See [`count_with`].
pub fn count<S: RecordSource + ?Sized>(
    source: &mut S,
    reference: Option<&dyn ReferenceProvider>,
    only_merged: bool,
    species: Option<&[String]>,
) -> Result<Vec<LegacyCounts>, LegacyError> {
    count_with(source, reference, only_merged, species, Threads::ONE)
}

/// Counts the reads of `source` as DamageProfiler 1.1 counts them, with all
/// groups in memory at once. See [`count_groups`], which is the same without
/// that cost.
pub fn count_with<S: RecordSource + ?Sized>(
    source: &mut S,
    reference: Option<&dyn ReferenceProvider>,
    only_merged: bool,
    species: Option<&[String]>,
    threads: Threads,
) -> Result<Vec<LegacyCounts>, LegacyError> {
    count_groups(source, reference, only_merged, species, threads).map(Iterator::collect)
}

/// Counts the reads of `source` as DamageProfiler 1.1 counts them.
///
/// Unmapped reads are left out, and with `only_merged` every read whose name
/// does not start with `M_`. No other flag is looked at (D-08).
///
/// Without `species` there is one set of counts for all reads. With it there
/// is one per name, in the given order, each for the reads whose reference
/// sequence has exactly that name. The Java tool reads the input once per
/// name; one pass gives the same counts, and it takes no longer for many
/// names than for one.
///
/// The result does not depend on `threads`: counters are added up, and the
/// order in which read lengths were first seen is joined batch by batch in the
/// order of the input ([`pool`]).
pub fn count_groups<S: RecordSource + ?Sized>(
    source: &mut S,
    reference: Option<&dyn ReferenceProvider>,
    only_merged: bool,
    species: Option<&[String]>,
    threads: Threads,
) -> Result<LegacyGroups, LegacyError> {
    let header = source.header().clone();
    let selection = Selection::new(&header, species);
    let shared = Shared::new(threads);
    let mut in_order: HashMap<u32, InOrder> = HashMap::new();

    let counters = pool::run(
        source,
        threads,
        || LegacyCounter {
            resolver: ReferenceResolver::new(&header, reference),
            only_merged,
            selection: &selection,
            sums: shared.local(),
            records: 0,
        },
        |batch: Vec<(u32, InOrder)>| {
            for (group, part) in batch {
                match in_order.entry(group) {
                    Entry::Occupied(entry) => entry.into_mut().append(part),
                    Entry::Vacant(entry) => {
                        entry.insert(part);
                    }
                }
            }
        },
    )
    .map_err(|stop| match stop {
        Stop::Read(error) => LegacyError::Read(error),
        Stop::Count(error) => error,
    })?;
    let records = counters.iter().map(|counter| counter.records).sum();
    let sums = shared.collect(counters.into_iter().map(|counter| counter.sums));

    let names: Vec<Option<String>> = match species {
        Some(names) => names.iter().cloned().map(Some).collect(),
        None => vec![None],
    };
    Ok(LegacyGroups {
        header,
        names: names.into_iter(),
        next: 0,
        sums,
        in_order,
        records,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sample_name_is_the_last_path_component() {
        assert_eq!(sample_name("basic.sam"), "basic.sam");
        assert_eq!(sample_name("data/run 1/basic.sam"), "basic.sam");
        assert_eq!(sample_name("/data/basic.sam"), "basic.sam");
        assert_eq!(sample_name("data/dir/"), "dir");
        assert_eq!(sample_name(""), "");
    }

    #[test]
    fn one_reference_sequence_is_told_from_several() {
        let mut placement = Placement::default();
        assert_eq!(placement, Placement::Nowhere);
        placement.add(Some(3));
        placement.add(Some(3));
        assert_eq!(placement, Placement::One(Some(3)));
        // A read that is not placed counts as a place of its own.
        let mut unplaced = Placement::One(None);
        unplaced.add(None);
        assert_eq!(unplaced, Placement::One(None));
        unplaced.add(Some(0));
        assert_eq!(unplaced, Placement::Several);

        // What two threads saw, put together.
        let merged = |a: Placement, b: Placement| {
            let mut both = a;
            both.merge(b);
            both
        };
        let (three, four) = (Placement::One(Some(3)), Placement::One(Some(4)));
        assert_eq!(merged(Placement::Nowhere, three), three);
        assert_eq!(merged(three, Placement::Nowhere), three);
        assert_eq!(merged(three, three), three);
        assert_eq!(merged(three, four), Placement::Several);
        assert_eq!(merged(Placement::Several, three), Placement::Several);
        assert_eq!(merged(three, Placement::Several), Placement::Several);
        assert_eq!(
            merged(Placement::Nowhere, Placement::Nowhere),
            Placement::Nowhere
        );
    }

    #[test]
    fn nothing_to_divide_by_gives_zero() {
        assert_eq!(ratio(0, 0), 0.0);
        assert_eq!(ratio(3, 0), 0.0);
        assert_eq!(ratio(1, 4), 0.25);
    }

    #[test]
    fn every_listed_file_has_content_and_no_other() {
        let tally = Tally::dp11();
        let first_seen = FirstSeen::new();
        let report = LegacyReport {
            tally: &tally,
            first_seen: &first_seen,
            used_reads: 0,
            input: "empty.sam",
            reference: "",
            threshold: 25,
            version: "1.1",
            compat: Compat::Java,
        };
        for name in FILES {
            assert!(report.file(name).is_some(), "{name}");
        }
        assert_eq!(report.file("DamagePlot.pdf"), None);
    }

    /// D-19. Twelve read lengths that fall into one slot of a Java hash map:
    /// the map grows to 64 slots and then turns the slot into a tree.
    #[test]
    fn says_when_the_order_of_the_java_tool_is_not_certain() {
        let first_seen = FirstSeen::new();
        let report = |tally: &Tally, compat| {
            LegacyReport {
                tally,
                first_seen: &first_seen,
                used_reads: tally.reads,
                input: "reads.sam",
                reference: "",
                threshold: 25,
                version: "1.1",
                compat,
            }
            .order_is_known()
        };

        let mut few = Tally::dp11();
        let mut crowded = Tally::dp11();
        for index in 0..12 {
            few.lengths[0].add(30 + index);
            crowded.lengths[0].add(1 + 64 * index);
        }
        assert!(report(&few, Compat::Java));
        assert!(!report(&crowded, Compat::Java));
        assert!(report(&crowded, Compat::Fixed));
    }
}
