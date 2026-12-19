//! The `dp-1.1` path against what DamageProfiler 1.1 really wrote.
//!
//! The expected numbers are the golden files under `tests/golden/damageprofiler`,
//! produced by running the Java tool from its pinned container. This test sends
//! the same input through the engine as far as it exists: [`AlignmentFile`] reads
//! the records, [`ReferenceResolver::htsjdk`] finds the reference under each of
//! them from the `MD` tag or the FASTA, [`Dp11View`] turns both into columns and
//! a [`Tally`] counts them. The counters are compared with three of the Java
//! tables:
//!
//! * `misincorporation.txt`: reference composition and every substitution and
//!   indel column, per end, strand and position
//! * `DNA_composition_sample.txt`: read composition
//! * `lgdistribution.txt`: read lengths per strand
//!
//! and with the set of edit distances in `editDistance.txt` (the Java tool writes
//! every count there as 0, so only the distances themselves can be compared).
//!
//! Where the Java tool reports that it recomputed a read's `MD` tag or skipped a
//! read, the same reads must take the same route here; where it gives up with
//! exit code 1, the resolver must fail at the same read.
//!
//! Every input is also counted a second time with its reads dealt to three
//! tallies that are merged at the end, which must give the same counters.

mod common;

use std::collections::{BTreeMap, BTreeSet};
use std::fs;

use damageprofiler_core::counts::{End, Symbol};
use damageprofiler_core::histogram::Histogram;
use damageprofiler_core::java_format::double_to_string;
use damageprofiler_core::md::MdError;
use damageprofiler_core::record::{Record, Strand};
use damageprofiler_core::reference::{IndexedFasta, ReferenceProvider};
use damageprofiler_core::resolve::{Origin, ReferenceResolver, ResolveError};
use damageprofiler_core::source::{AlignmentFile, RecordSource};
use damageprofiler_core::statistics::{FirstSeen, Summary, dp11_summary};
use damageprofiler_core::tally::{Accumulator, Tally};
use damageprofiler_core::view::{AlignmentView, Dp11View};

/// What happened to the reads of one input.
struct Run {
    tally: Tally,
    /// The order in which read lengths first appeared.
    first_seen: FirstSeen,
    /// Reads whose reference had to be computed after their own `MD` tag failed,
    /// or for which the computed one failed: the Java tool announces both.
    recomputed: Vec<String>,
    /// Reads that gave no usable reference even then.
    skipped: Vec<String>,
}

fn golden(case: &str) -> std::path::PathBuf {
    let dir = common::repository()
        .join("tests/golden/damageprofiler")
        .join(case);
    assert!(dir.is_dir(), "no golden case {case}");
    dir.join("expected")
}

/// Sends a fixture through reader, resolver and view. An error that makes the Java
/// tool stop is returned with the name of the read.
fn run(
    input: &str,
    fasta: Option<&str>,
    keep: impl Fn(&Record) -> bool,
) -> Result<Run, (String, ResolveError)> {
    let fixtures = common::repository().join("tests/fixtures");
    let mut file = AlignmentFile::open(fixtures.join(input)).expect("fixture opens");
    let header = file.header().clone();
    let fasta = fasta.map(|name| IndexedFasta::open(fixtures.join(name)).expect("reference opens"));
    let provider = fasta.as_ref().map(|f| f as &dyn ReferenceProvider);
    let mut resolver = ReferenceResolver::new(&header, provider);
    // Two sinks at once: the counters, and the order in which lengths first appear.
    let mut sinks = (Tally::dp11(), FirstSeen::new());
    let (mut recomputed, mut skipped) = (Vec::new(), Vec::new());
    // The same reads again, dealt to three tallies as three threads would get them.
    let mut parts = [Tally::dp11(), Tally::dp11(), Tally::dp11()];
    let mut used = 0usize;
    let mut record = Record::default();
    while file.read_record(&mut record).expect("fixture record") {
        if !keep(&record) {
            continue;
        }
        let name = record.to_string();
        match resolver.htsjdk(&record) {
            Ok((reference, origin)) => {
                if matches!(origin, Origin::ReferenceAfterMd(_)) {
                    recomputed.push(name);
                }
                Dp11View
                    .walk(&record, &reference, &mut sinks)
                    .expect("fixture record");
                Dp11View
                    .walk(&record, &reference, &mut parts[used % 3])
                    .expect("fixture record");
                used += 1;
            }
            Err(ResolveError::Unusable { .. }) => {
                recomputed.push(name.clone());
                skipped.push(name);
            }
            Err(error) => return Err((name, error)),
        }
    }
    let (tally, first_seen) = sinks;
    let run = Run {
        tally,
        first_seen,
        recomputed,
        skipped,
    };
    assert_eq!(run.tally.reads, used as u64);
    let mut merged = run.tally.fresh();
    for part in parts.iter().rev() {
        merged.merge(part);
    }
    assert_eq!(
        merged, run.tally,
        "{input}: merged tallies differ from one tally"
    );
    Ok(run)
}

fn table(case: &str, file: &str) -> Vec<Vec<String>> {
    let path = common::repository()
        .join("tests/golden/damageprofiler")
        .join(case)
        .join("expected")
        .join(file);
    fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("{}: {e}", path.display()))
        .lines()
        .filter(|line| !line.starts_with('#'))
        .skip(1) // column names
        .map(|line| line.split('\t').map(str::to_owned).collect())
        .collect()
}

/// A count printed by Java's `Double.toString`, such as `12.0`.
fn count(text: &str) -> u64 {
    let value: f64 = text
        .parse()
        .unwrap_or_else(|_| panic!("not a number: {text}"));
    assert_eq!(value.fract(), 0.0, "{text}");
    value as u64
}

fn block(row: &[String]) -> (End, Strand, u32) {
    let end = match row[1].as_str() {
        "5p" => End::Five,
        "3p" => End::Three,
        other => panic!("end {other}"),
    };
    let strand = if row[2] == "+" {
        Strand::Forward
    } else {
        Strand::Reverse
    };
    (end, strand, row[3].parse::<u32>().expect("position") - 1)
}

fn check_misincorporation(case: &str, tally: &Tally) {
    let rows = table(case, "misincorporation.txt");
    assert_eq!(
        rows.len(),
        4 * tally.counts.window() as usize,
        "{case}: rows"
    );
    // Reference base, read base, in the column order of the file.
    use Symbol::{A, C, G, Gap, T};
    const SUBSTITUTIONS: [(Symbol, Symbol); 12] = [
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
    ];
    for mut row in rows {
        if row.len() == 29 {
            // Known defect of 1.1: no tab between G>T and A>- in three of the four
            // blocks, so two counts run together as in "0.00.0".
            let joined = row.remove(20);
            let split = joined.find(".0").expect("two counts") + 2;
            row.insert(20, joined[..split].to_owned());
            row.insert(21, joined[split..].to_owned());
        }
        assert_eq!(row.len(), 30, "{case}: {row:?}");
        let (end, strand, position) = block(&row);
        let at = format!("{case} {end:?} {strand:?} position {}", position + 1);

        let composition =
            Symbol::BASES.map(|base| tally.counts.reference_total(end, strand, position, base));
        for (i, base) in "ACGT".chars().enumerate() {
            assert_eq!(composition[i], count(&row[4 + i]), "{at}: reference {base}");
        }
        assert_eq!(
            composition.iter().sum::<u64>(),
            count(&row[8]),
            "{at}: Total"
        );
        for (i, (reference, read)) in SUBSTITUTIONS.into_iter().enumerate() {
            assert_eq!(
                tally.counts.get(end, strand, position, reference, read),
                count(&row[9 + i]),
                "{at}: {}>{}",
                reference.to_char(),
                read.to_char()
            );
        }
        // A>- T>- C>- G>-: a reference base facing a gap, which this view never reports.
        for (i, reference) in [A, T, C, G].into_iter().enumerate() {
            assert_eq!(
                tally.counts.get(end, strand, position, reference, Gap),
                count(&row[21 + i]),
                "{at}: deletion"
            );
        }
        // ->A ->T ->C ->G. The Java code files a gap facing a gap under ->T and never
        // counts an inserted T, so that column is compared with a count that is always 0.
        for (i, read) in [A, Gap, C, G].into_iter().enumerate() {
            assert_eq!(
                tally.counts.get(end, strand, position, Gap, read),
                count(&row[25 + i]),
                "{at}: insertion"
            );
        }
        assert_eq!(count(&row[29]), 0, "{at}: S");
    }
}

fn check_sample_composition(case: &str, tally: &Tally) {
    let rows = table(case, "DNA_composition_sample.txt");
    assert_eq!(
        rows.len(),
        4 * tally.counts.window() as usize,
        "{case}: rows"
    );
    for row in rows {
        let (end, strand, position) = block(&row);
        let composition = Symbol::BASES
            .map(|base| tally.counts.read_total(end, strand, position, base))
            .to_vec();
        let expected: Vec<u64> = row[4..8]
            .iter()
            .map(|n| n.parse().expect("count"))
            .collect();
        assert_eq!(
            composition,
            expected,
            "{case} {end:?} {strand:?} position {}",
            position + 1
        );
        assert_eq!(
            composition.iter().sum::<u64>(),
            row[8].parse::<u64>().expect("total")
        );
    }
}

fn lengths(tally: &Tally) -> BTreeMap<(char, u32), u64> {
    let of = |sign, strand| {
        tally
            .lengths(strand)
            .iter()
            .map(move |(length, n)| ((sign, length), n))
    };
    of('+', Strand::Forward)
        .chain(of('-', Strand::Reverse))
        .collect()
}

fn java_lengths(case: &str) -> BTreeMap<(char, u32), u64> {
    table(case, "lgdistribution.txt")
        .into_iter()
        .map(|row| {
            (
                (row[0].chars().next().unwrap(), row[1].parse().unwrap()),
                row[2].parse().unwrap(),
            )
        })
        .collect()
}

fn check_edit_distances(case: &str, tally: &Tally) {
    let expected: BTreeSet<u32> = table(case, "editDistance.txt")
        .into_iter()
        .map(|row| count(&row[0]) as u32)
        .collect();
    let counted: BTreeSet<u32> = tally
        .edit_distances
        .iter()
        .map(|(distance, _)| distance)
        .collect();
    assert_eq!(counted, expected, "{case}: edit distances");
    assert_eq!(
        tally.edit_distances.total(),
        tally.reads,
        "{case}: one distance per read"
    );
}

/// The reads the Java tool reported on its error stream: those whose tag it
/// recomputed (successfully or not) and those it skipped.
fn java_messages(case: &str) -> (Vec<String>, Vec<String>) {
    let path = golden(case).join("_stderr.txt");
    let text = fs::read_to_string(&path).unwrap_or_default();
    let lines: Vec<&str> = text.lines().collect();
    let recomputed = lines
        .windows(2)
        .filter(|pair| pair[1] == "MD and NM value will be re-calculated.")
        .map(|pair| pair[0].to_owned())
        .collect();
    let skipped = lines
        .iter()
        .filter_map(|line| {
            line.strip_prefix("Re-calculation failed. Record ")?
                .strip_suffix(" will be skipped.")
        })
        .map(str::to_owned)
        .collect();
    (recomputed, skipped)
}

/// Everything but the length table.
fn check_counts(
    case: &str,
    input: &str,
    fasta: Option<&str>,
    keep: impl Fn(&Record) -> bool,
) -> Run {
    let run =
        run(input, fasta, keep).unwrap_or_else(|(read, error)| panic!("{case}: {read}: {error}"));
    assert!(run.tally.reads > 0, "{case}: no reads");
    check_misincorporation(case, &run.tally);
    check_sample_composition(case, &run.tally);
    check_edit_distances(case, &run.tally);
    let (recomputed, skipped) = java_messages(case);
    assert_eq!(
        run.recomputed, recomputed,
        "{case}: reads with a recomputed MD tag"
    );
    assert_eq!(run.skipped, skipped, "{case}: skipped reads");
    run
}

/// `summary_stats` of `dmgprof.json` as the Java tool wrote it: mean, standard
/// deviation, median.
fn java_summary(case: &str) -> [String; 3] {
    let json = fs::read_to_string(golden(case).join("dmgprof.json")).expect("dmgprof.json");
    let start = json.find("\"summary_stats\": {").expect("summary_stats");
    let object = &json[start..];
    let object = &object[..object.find('}').expect("end of summary_stats")];
    ["mean_readlength", "std", "median"].map(|key| {
        let key = format!("\"{key}\": ");
        let at = object
            .find(&key)
            .unwrap_or_else(|| panic!("{case}: no {key}"));
        let value = &object[at + key.len()..];
        value[..value.find([',', '\n']).unwrap_or(value.len())]
            .trim()
            .to_owned()
    })
}

/// The summary statistics of the Java tool, from its own way of counting.
fn check_summary(case: &str, lengths: &[Histogram; 2], first_seen: &FirstSeen) {
    let summary = dp11_summary(lengths, first_seen);
    assert!(summary.order_is_known, "{case}");
    assert_eq!(
        [summary.mean, summary.std_dev, summary.median].map(double_to_string),
        java_summary(case),
        "{case}: mean, standard deviation, median"
    );
}

fn check(case: &str, input: &str, fasta: Option<&str>, keep: impl Fn(&Record) -> bool) {
    let run = check_counts(case, input, fasta, keep);
    assert_eq!(lengths(&run.tally), java_lengths(case), "{case}: lengths");
    check_summary(case, &run.tally.lengths, &run.first_seen);
}

/// A case in which the Java tool wrote no table and left with exit code 1.
fn stops(case: &str, input: &str) -> (String, ResolveError) {
    let expected = golden(case);
    assert!(
        !expected.join("misincorporation.txt").exists(),
        "{case}: the Java tool wrote tables"
    );
    let provenance = fs::read_to_string(expected.join("../provenance.json")).expect("provenance");
    assert!(
        provenance.contains("\"exit_code\": 1"),
        "{case}: the Java tool did not exit with 1"
    );
    match run(input, None, mapped) {
        Ok(_) => panic!("{case}: every read was resolved"),
        Err(stop) => stop,
    }
}

/// The only filter of the Java tool: the unmapped flag.
fn mapped(record: &Record) -> bool {
    !record.flags.is_unmapped()
}

#[test]
fn basic() {
    check("basic", "basic.sam", None, mapped);
}

#[test]
fn soft_clips() {
    check("softclip", "softclip.sam", None, mapped);
}

#[test]
fn insertions_and_deletions() {
    check("indels", "indels.sam", None, mapped);
}

#[test]
fn every_flag_but_unmapped_is_used() {
    check("flags", "flags.sam", None, mapped);
}

#[test]
fn only_merged_reads() {
    check("only-merged", "merged_names.sam", None, |r| {
        mapped(r) && r.name.starts_with(b"M_")
    });
}

#[test]
fn two_references() {
    check("two-refs-default", "two_refs.sam", None, mapped);
}

#[test]
fn other_reference_names() {
    check("chrT-md", "basic_chrT.sam", None, mapped);
    check("gi-name-md-and-reference", "gi.sam", Some("gi.fa"), mapped);
}

#[test]
fn bam_gives_what_sam_gives() {
    for (case, input) in [
        ("softclip", "bam/softclip.bam"),
        ("indels", "bam/indels.bam"),
        ("flags", "bam/flags.bam"),
        ("two-refs-default", "bam/two_refs.bam"),
        ("md-shapes", "bam/md_shapes.bam"),
    ] {
        check(case, input, None, mapped);
    }
}

#[test]
fn md_tags_win_over_the_reference() {
    check(
        "chrT-md-and-reference",
        "basic_chrT.sam",
        Some("chrT.fa"),
        mapped,
    );
}

#[test]
fn reads_without_md_use_the_reference() {
    check(
        "chrT-no-md-with-reference",
        "basic_chrT_no_md.sam",
        Some("chrT.fa"),
        mapped,
    );
}

#[test]
fn unusual_md_tags_and_every_cigar_operation() {
    check("md-shapes", "md_shapes.sam", None, mapped);
}

#[test]
fn malformed_md_tags_are_recomputed_from_the_reference() {
    check(
        "md-malformed-with-reference",
        "md_malformed.sam",
        Some("masked.fa"),
        mapped,
    );
}

/// Deviation D-17. When the Java tool only notices a bad `MD` tag after it has
/// entered the read's length, and then recomputes the tag, the read is in the
/// length table twice. Here it is counted once; all other numbers agree.
#[test]
fn a_read_the_java_tool_counts_twice_is_counted_once() {
    let case = "md-run-over-deletion-clipped";
    let run = check_counts(
        case,
        "md_run_over_deletion_clipped.sam",
        Some("masked.fa"),
        mapped,
    );
    assert_eq!(
        java_lengths(case),
        BTreeMap::from([(('+', 22), 2), (('+', 30), 1)])
    );
    assert_eq!(
        lengths(&run.tally),
        BTreeMap::from([(('+', 22), 1), (('+', 30), 1)])
    );
    // The Java tool's summary statistics follow from its own table.
    let mut java = [Histogram::new(), Histogram::new()];
    java[0].add_n(22, 2);
    java[0].add_n(30, 1);
    check_summary(case, &java, &run.first_seen);
}

/// Deviation D-03: the Java tool's statistics are not those of the reads. It takes
/// every length once more than it occurred on each strand.
#[test]
fn exact_statistics_are_those_of_the_reads() {
    let case = "basic";
    let run = run("basic.sam", None, mapped).expect("every read resolves");
    let exact = Summary::of(&run.tally.lengths).expect("reads");

    // The same from the Java tool's length table, value by value.
    let mut values: Vec<f64> = java_lengths(case)
        .into_iter()
        .flat_map(|((_, length), count)| std::iter::repeat_n(f64::from(length), count as usize))
        .collect();
    values.sort_by(f64::total_cmp);
    let n = values.len() as f64;
    let mean = values.iter().sum::<f64>() / n;
    let variance = values.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / (n - 1.0);
    let median = (values[(values.len() - 1) / 2] + values[values.len() / 2]) / 2.0;
    assert_eq!(exact.reads, values.len() as u64);
    assert!((exact.mean - mean).abs() < 1e-12, "{} {mean}", exact.mean);
    assert!(
        (exact.std_dev - variance.sqrt()).abs() < 1e-12,
        "{}",
        exact.std_dev
    );
    assert_eq!(exact.median, median);

    let java = java_summary(case).map(|text| text.parse::<f64>().expect("a number"));
    assert!(
        (exact.mean - java[0]).abs() > 0.01,
        "mean {} {}",
        exact.mean,
        java[0]
    );
    assert!(
        (exact.std_dev - java[1]).abs() > 0.01,
        "std {} {}",
        exact.std_dev,
        java[1]
    );
}

#[test]
fn masked_and_ambiguous_reference_bases() {
    check(
        "no-md-masked-reference",
        "no_md_masked.sam",
        Some("masked.fa"),
        mapped,
    );
}

#[test]
fn no_md_and_no_reference_stops() {
    let (_, error) = stops("chrT-no-md-no-reference", "basic_chrT_no_md.sam");
    assert!(matches!(error, ResolveError::NoMd), "{error}");
}

#[test]
fn malformed_md_and_no_reference_stops_at_the_first_bad_read() {
    let case = "md-malformed-no-reference";
    let (read, error) = stops(case, "md_malformed.sam");
    assert!(
        matches!(error, ResolveError::Md(MdError::TooShort)),
        "{error}"
    );
    // The Java tool names the read it gave up on.
    let (reported, _) = java_messages(case);
    assert_eq!(vec![read], reported);
}
