//! Counts far beyond 2^31 reads are written without loss.
//!
//! The Java tool keeps one value per read and cannot get there. Here every
//! counter has 64 bits, and this test shows that nothing on the way to the
//! files falls back to fewer: 2,000 made-up reads are counted once, and the
//! counters are then added to themselves until they hold what counting the
//! same reads 7,013,249,125 times gives. In the files of the result every
//! count has to be that many times the count of the single pass, and every
//! frequency has to be the same to the last digit, since it is a quotient of
//! two counts that grew by the same factor.
//!
//! The factor is more than 2^32 and not a power of two, so a count that went
//! through 32 bits or through a floating-point number of single precision
//! comes out wrong whatever it was before.
//!
//! `cargo xtask scale` runs the whole program on more than 2^31 records; this
//! test is the part that fits into every test run.

mod common;

use std::fs;
use std::path::{Path, PathBuf};

use common::many_reads;
use damageprofiler_core::legacy::{self, Compat, LegacyReport};
use damageprofiler_core::profile::{self, Profile, ProfileReport};
use damageprofiler_core::source::AlignmentFile;
use damageprofiler_core::tally::{Accumulator, Tally};

/// How many times the reads are counted, as far as the counters can tell.
const FACTOR: u64 = (1 << 32) + 2_718_281_829;

/// The made-up reads as a file.
fn input(test: &str) -> PathBuf {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("beyond")
        .join(test);
    fs::create_dir_all(&directory).expect("directory");
    let path = directory.join("reads.sam");
    fs::write(&path, many_reads::sam(&many_reads::records(2_000))).expect("file written");
    path
}

/// The tally of `FACTOR` passes over the reads of `single`, by merging alone:
/// the factor is built up from its binary digits, the highest first.
fn multiplied(single: &Tally) -> Tally {
    let mut tally = single.clone();
    for digit in (0..FACTOR.ilog2()).rev() {
        let copy = tally.clone();
        tally.merge(&copy);
        if FACTOR >> digit & 1 == 1 {
            tally.merge(single);
        }
    }
    tally
}

/// Compares two tables line by line. Lines that start with `#` and the line
/// of column names have to be equal. In the other lines, the columns named in
/// `counts` have to hold `FACTOR` times the number of the single pass, and all
/// other columns the same text. With `any_order`, the lines after the names
/// are compared as sorted lists, for a table whose row order depends on the
/// number of reads.
fn assert_multiplied(name: &str, single: &str, many: &str, counts: &[&str], any_order: bool) {
    let rows = |text: &str| -> (Vec<String>, Vec<String>) {
        let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
        let names = lines
            .iter()
            .position(|line| !line.starts_with('#'))
            .expect("a line of column names");
        let mut body = lines.split_off(names + 1);
        if any_order {
            body.sort();
        }
        (lines, body)
    };
    let (single_head, single_body) = rows(single);
    let (many_head, many_body) = rows(many);
    assert_eq!(many_head, single_head, "{name}: lines before the rows");
    assert_eq!(many_body.len(), single_body.len(), "{name}: number of rows");
    assert!(!single_body.is_empty(), "{name}: no rows to compare");
    let columns: Vec<&str> = single_head
        .last()
        .expect("column names")
        .split('\t')
        .collect();
    for count in counts {
        assert!(columns.contains(count), "{name} has no column {count}");
    }
    let mut multiplied = 0u64;
    for (single_row, many_row) in single_body.iter().zip(&many_body) {
        let single_fields: Vec<&str> = single_row.split('\t').collect();
        let many_fields: Vec<&str> = many_row.split('\t').collect();
        assert_eq!(many_fields.len(), single_fields.len(), "{name}: {many_row}");
        for (index, (one, all)) in single_fields.iter().zip(&many_fields).enumerate() {
            // The legacy tables have rows with a field more than names
            // (D-02); such a field is not a count.
            if columns
                .get(index)
                .is_some_and(|column| counts.contains(column))
            {
                // Counts are whole numbers below 2^53 here, so `f64` holds
                // them exactly, also where Java wrote them with an exponent.
                let one: f64 = one.parse().unwrap_or_else(|_| panic!("{name}: {one}"));
                let all: f64 = all.parse().unwrap_or_else(|_| panic!("{name}: {all}"));
                assert!(
                    one.fract() == 0.0 && one * (FACTOR as f64) < 9.0e15,
                    "{name}: {one}"
                );
                assert_eq!(
                    all,
                    one * FACTOR as f64,
                    "{name}: {many_row}\nsingle: {single_row}"
                );
                multiplied += u64::from(one > 0.0);
            } else {
                assert_eq!(all, one, "{name}: {many_row}\nsingle: {single_row}");
            }
        }
    }
    assert!(
        multiplied > 0 || counts.is_empty(),
        "{name}: every count is zero"
    );
}

#[test]
fn the_tables_of_profile() {
    let path = input("profile");
    let mut file = AlignmentFile::open(&path).expect("the file opens");
    let single = profile::count(&mut file, None, 25).expect("the reads are counted");
    assert!(single.used() > 1_800);

    let many = Profile {
        tally: multiplied(&single.tally),
        records: single.records * FACTOR,
        not_sampled: 0,
        filter: single.filter,
        filtered: single.filtered.map(|count| count * FACTOR),
        skipped: single.skipped.map(|count| count * FACTOR),
        skipped_examples: single.skipped_examples.clone(),
        md_replaced: single.md_replaced * FACTOR,
        md_differs: single.md_differs * FACTOR,
        by: single.by.clone(),
        strata: Vec::new(),
        mapdamage: None,
        pmdtools: None,
        genome: None,
        pairs: single.pairs,
        mates: single.mates.map(|count| count * FACTOR),
        mask: single.mask,
        masked: single.masked * FACTOR,
    };
    assert_eq!(many.used(), single.used() * FACTOR);
    assert!(many.used() > 1 << 42);

    let report = |profile| ProfileReport {
        profile,
        input: "reads.sam",
        reference: None,
        version: "test",
        min_reads_per_stratum: 1,
        sampling: damageprofiler_core::sampling::Sampling::ALL,
        selection: None,
        library: damageprofiler_core::library::Library::default(),
        mask: None,
    };
    let (single_report, many_report) = (report(&single), report(&many));
    for (name, counts) in [
        ("counts.tsv", &["count"][..]),
        ("lengths.tsv", &["count"]),
        ("edit_distance.tsv", &["count"]),
        ("composition.tsv", &["A", "C", "G", "T", "N"]),
        // How often each reference base was covered, then frequencies.
        ("frequencies.tsv", &["A", "C", "G", "T"]),
    ] {
        let file = |report: &ProfileReport<'_>| report.file(name).expect("a file of the profile");
        assert_multiplied(
            name,
            &file(&single_report),
            &file(&many_report),
            counts,
            false,
        );
    }

    // The summary: numbers of reads grow, the statistics of the lengths stay.
    let json = |report: &ProfileReport<'_>| -> serde_json::Value {
        serde_json::from_str(&report.json()).expect("valid JSON")
    };
    let (single_json, many_json) = (json(&single_report), json(&many_report));
    let number = |value: &serde_json::Value, pointer: &str| -> f64 {
        value
            .pointer(pointer)
            .and_then(serde_json::Value::as_f64)
            .unwrap_or_else(|| panic!("no number at {pointer}"))
    };
    for pointer in [
        "/reads/records",
        "/reads/used",
        "/reads/filtered/duplicate",
        "/strata/0/reads",
        "/strata/0/reads_forward",
        "/strata/0/reads_reverse",
    ] {
        assert_eq!(
            number(&many_json, pointer),
            number(&single_json, pointer) * FACTOR as f64,
            "{pointer}"
        );
        assert!(number(&single_json, pointer) > 0.0, "{pointer}");
    }
    for pointer in ["/strata/0/length/mean", "/strata/0/length/median"] {
        assert_eq!(
            number(&many_json, pointer),
            number(&single_json, pointer),
            "{pointer}"
        );
    }
    // The standard deviation divides by one less than the number of reads,
    // which for so many is the number itself.
    let reads = number(&single_json, "/strata/0/reads");
    let expected =
        number(&single_json, "/strata/0/length/std_dev") * ((reads - 1.0) / reads).sqrt();
    let found = number(&many_json, "/strata/0/length/std_dev");
    assert!((found - expected).abs() < 1e-9, "{found} is not {expected}");
}

#[test]
fn the_files_of_legacy() {
    let path = input("legacy");
    let mut file = AlignmentFile::open(&path).expect("the file opens");
    let groups = legacy::count(&mut file, None, false, None).expect("the reads are counted");
    let group = &groups[0];
    assert_eq!(group.used_reads, 2_000);
    let many_tally = multiplied(&group.tally);
    assert_eq!(many_tally.reads, group.tally.reads * FACTOR);

    let report = |tally, used_reads, compat| LegacyReport {
        tally,
        first_seen: &group.first_seen,
        used_reads,
        input: "reads.sam",
        reference: &group.reference,
        threshold: 25,
        version: "1.1",
        compat,
    };
    let single = report(&group.tally, group.used_reads, Compat::Java);
    let many = report(&many_tally, group.used_reads * FACTOR, Compat::Java);
    let counts_of_positions = [
        "A", "C", "G", "T", "Total", "G>A", "C>T", "A>G", "T>C", "A>C", "A>T", "C>G", "C>A", "T>G",
        "T>A", "G>C", "G>T", "A>-", "T>-", "C>-", "G>-", "->A", "->T", "->C", "->G", "S",
    ];
    for (name, counts, any_order) in [
        ("lgdistribution.txt", &["Occurrences"][..], false),
        (
            "DNA_composition_sample.txt",
            &["A", "C", "G", "T", "Total"],
            false,
        ),
        // Frequencies only.
        ("DNA_comp_genome.txt", &[], false),
        ("5pCtoT_freq.txt", &[], false),
        ("3pGtoA_freq.txt", &[], false),
        ("5p_freq_misincorporations.txt", &[], false),
        ("3p_freq_misincorporations.txt", &[], false),
        // Zero for every distance (D-01), in an order that depends on the
        // number of reads (D-19).
        ("editDistance.txt", &[], true),
    ] {
        let file = |report: &LegacyReport<'_>| report.file(name).expect("a legacy file");
        assert_multiplied(name, &file(&single), &file(&many), counts, any_order);
    }

    // `misincorporation.txt` as the Java tool writes it lacks a tab in most
    // rows, so that two numbers run together (D-02). The columns can be told
    // apart in the corrected layout, which holds the same numbers.
    let fixed = |tally, used_reads| {
        report(tally, used_reads, Compat::Fixed)
            .file("misincorporation.txt")
            .expect("a legacy file")
    };
    assert_multiplied(
        "misincorporation.txt",
        &fixed(&group.tally, group.used_reads),
        &fixed(&many_tally, group.used_reads * FACTOR),
        &counts_of_positions,
        false,
    );
    // The Java layout differs from it by those tabs and nothing else.
    let java = many.file("misincorporation.txt").expect("a legacy file");
    let without_tabs = |text: &str| text.replace('\t', "");
    assert_eq!(
        without_tabs(&java),
        without_tabs(&fixed(&many_tally, group.used_reads * FACTOR))
    );
    assert!(
        java.contains("E12\t") || java.contains("E13\t"),
        "no count of the size that is meant here"
    );

    // `dmgprof.json` as the Java tool writes it takes one addition per read
    // for its statistics, which no test can wait for at this size. With the
    // defects corrected the statistics come from the histograms.
    let json = |tally, used_reads| -> serde_json::Value {
        let text = report(tally, used_reads, Compat::Fixed)
            .file("dmgprof.json")
            .expect("a legacy file");
        serde_json::from_str(&text).expect("valid JSON")
    };
    let single = json(&group.tally, group.used_reads);
    let many = json(&many_tally, group.used_reads * FACTOR);
    for key in ["dmg_5p", "dmg_3p"] {
        assert_eq!(many[key], single[key], "{key}");
    }
    for key in ["median", "mean_readlength"] {
        assert_eq!(
            many["summary_stats"][key], single["summary_stats"][key],
            "{key}"
        );
    }
    let mut reads = 0;
    for key in ["lendist_fw", "lendist_rv"] {
        let lengths = single[key].as_object().expect("an object");
        assert!(lengths.len() > 100, "{key}: only {} lengths", lengths.len());
        for (length, count) in lengths {
            let count = count.as_u64().expect("a count");
            assert_eq!(
                many[key][length].as_u64(),
                Some(count * FACTOR),
                "{key} {length}"
            );
            reads += count;
        }
    }
    // The standard deviation divides by one less than the number of reads,
    // which for so many is the number itself.
    let deviation =
        |json: &serde_json::Value| json["summary_stats"]["std"].as_f64().expect("a number");
    let reads = reads as f64;
    let expected = deviation(&single) * ((reads - 1.0) / reads).sqrt();
    let found = deviation(&many);
    assert!((found - expected).abs() < 1e-9, "{found} is not {expected}");
}
