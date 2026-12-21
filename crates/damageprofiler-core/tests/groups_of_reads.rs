//! Reads counted per group (`--by`) are counted as the reads of that group
//! alone would be.
//!
//! The test does not take the groups from the code that makes them. It reads
//! each record line itself, works out which group the read belongs to and
//! what the group is called, writes the lines of every group into a file of
//! their own and has that file counted without groups. A run with groups has
//! to give exactly those groups, with those names, in the order of the
//! header, and each with the counters of its file.
//!
//! `legacy` with a list of names is held to the same: every name gives what a
//! run with that name alone gives.
//!
//! Each of these is repeated with other numbers of threads, other batch
//! sizes, and with so little room for the groups of a thread that they are
//! handed over to the shared store all the time.
//!
//! The input has what makes groups awkward: reads without a read group, read
//! groups that the header does not have, read groups without a sample or a
//! library, values with characters that the names of groups escape, a
//! reference sequence without reads and reads that are placed nowhere.

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use common::many_reads;
use damageprofiler_core::grouping::By;
use damageprofiler_core::legacy::{self, Compat};
use damageprofiler_core::pool::Threads;
use damageprofiler_core::profile::{self, FILES, Profile, ProfileReport};
use damageprofiler_core::sampling::Sampling;
use damageprofiler_core::source::{AlignmentFile, BatchSize};
use damageprofiler_core::tally::Tally;

/// A read group of the header: its `ID`, `SM` and `LB`, and next to each how
/// the output is to write it.
struct ReadGroup {
    id: (&'static str, &'static str),
    sample: Option<(&'static str, &'static str)>,
    library: Option<(&'static str, &'static str)>,
}

const READ_GROUPS: [ReadGroup; 6] = [
    ReadGroup {
        id: ("lane1", "lane1"),
        sample: Some(("ind1", "ind1")),
        library: Some(("lib1", "lib1")),
    },
    ReadGroup {
        id: ("lane2", "lane2"),
        sample: Some(("ind1", "ind1")),
        library: Some(("lib1", "lib1")),
    },
    ReadGroup {
        id: ("lane3", "lane3"),
        sample: Some(("ind1", "ind1")),
        library: Some(("lib2", "lib2")),
    },
    // No library.
    ReadGroup {
        id: ("lane4", "lane4"),
        sample: Some(("ind2", "ind2")),
        library: None,
    },
    // Neither sample nor library.
    ReadGroup {
        id: ("bare", "bare"),
        sample: None,
        library: None,
    },
    // The separator of names, the sign of an escape, and a library that is
    // called what an unknown value is written as.
    ReadGroup {
        id: ("odd;name", "odd%3Bname"),
        sample: Some(("50% of it", "50%25 of it")),
        library: Some(("*", "%2A")),
    },
];

/// The reference sequences: name in the input, name in the output. The last
/// one has no reads.
const REFERENCES: [(&str, &str); 3] = [
    ("chrA", "chrA"),
    ("chr;B%", "chr%3BB%25"),
    ("chrEmpty", "chrEmpty"),
];

fn header() -> String {
    let mut text = String::from("@HD\tVN:1.6\tSO:unsorted\n");
    for ((name, _), length) in REFERENCES.iter().zip([200_000, 50_000, 1_000]) {
        text.push_str(&format!("@SQ\tSN:{name}\tLN:{length}\n"));
    }
    for group in &READ_GROUPS {
        text.push_str(&format!("@RG\tID:{}", group.id.0));
        if let Some((sample, _)) = group.sample {
            text.push_str(&format!("\tSM:{sample}"));
        }
        if let Some((library, _)) = group.library {
            text.push_str(&format!("\tLB:{library}"));
        }
        text.push('\n');
    }
    text
}

/// The made-up reads of the other tests, given read groups and the reference
/// names of this test.
fn records(reads: usize) -> Vec<String> {
    many_reads::records(reads)
        .into_iter()
        .enumerate()
        .map(|(index, line)| {
            let mut line = if line.split('\t').nth(2) == Some("chrB") {
                many_reads::with_field(&line, 2, REFERENCES[1].0)
            } else {
                line
            };
            // Now and then a read that is placed nowhere, though not marked
            // as unmapped.
            if index % 211 == 0 {
                line = many_reads::with_field(&line, 2, "*");
                line = many_reads::with_field(&line, 3, "0");
            }
            // The read groups in turn, then a read without one, then one with
            // a read group that the header does not have. Seven of the first
            // and one of each of the others, so that groups differ in size.
            match index % 9 {
                7 => {}
                8 => line.push_str("\tRG:Z:not-in-the-header"),
                turn => {
                    let group = &READ_GROUPS[(index / 9 + turn) % READ_GROUPS.len()];
                    line.push_str(&format!("\tRG:Z:{}", group.id.0));
                }
            }
            line
        })
        .collect()
}

fn sam(records: &[&String]) -> String {
    let mut text = header();
    for record in records {
        text.push_str(record);
        text.push('\n');
    }
    text
}

/// What the group of a read is to be called, worked out from its record line.
fn group_of(line: &str, keys: &[&str]) -> String {
    let fields: Vec<&str> = line.split('\t').collect();
    let read_group = fields[11..]
        .iter()
        .find_map(|field| field.strip_prefix("RG:Z:"))
        .and_then(|id| READ_GROUPS.iter().find(|group| group.id.0 == id));
    let values: Vec<&str> = keys
        .iter()
        .map(|key| match *key {
            "reference" => REFERENCES
                .iter()
                .find(|(name, _)| *name == fields[2])
                .map_or("*", |(_, written)| written),
            "read-group" => read_group.map_or("*", |group| group.id.1),
            "sample" => read_group
                .and_then(|group| group.sample)
                .map_or("*", |(_, written)| written),
            "library" => read_group
                .and_then(|group| group.library)
                .map_or("*", |(_, written)| written),
            other => panic!("no key {other}"),
        })
        .collect();
    values.join(";")
}

/// A fresh directory for one test.
fn scratch(test: &str) -> PathBuf {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("groups")
        .join(test);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old directory removed");
    }
    fs::create_dir_all(&directory).expect("directory");
    directory
}

fn counted(path: &Path, by: &By, threads: Threads) -> Profile {
    let mut file = AlignmentFile::open_with(path, threads.unpackers()).expect("a file");
    profile::count_by(&mut file, None, 25, by, threads).expect("the reads are counted")
}

/// The counters of every group with a counted read, by the name of the group:
/// each from a file with the reads of that group only, counted without groups.
fn groups_one_by_one(
    directory: &Path,
    records: &[String],
    keys: &[&str],
) -> BTreeMap<String, Tally> {
    let mut lines: BTreeMap<String, Vec<&String>> = BTreeMap::new();
    for record in records {
        lines
            .entry(group_of(record, keys))
            .or_default()
            .push(record);
    }
    let mut groups = BTreeMap::new();
    for (index, (name, lines)) in lines.into_iter().enumerate() {
        let path = directory.join(format!("{}-{index}.sam", keys.join("-")));
        fs::write(&path, sam(&lines)).expect("file written");
        let alone = counted(&path, &By::NOTHING, Threads::ONE);
        assert!(alone.strata.is_empty(), "groups without having asked");
        // A group none of whose reads is counted is no group of the output.
        if alone.tally.reads > 0 {
            groups.insert(name, alone.tally);
        }
    }
    groups
}

const KEY_LISTS: [&[&str]; 9] = [
    &["reference"],
    &["read-group"],
    &["sample"],
    &["library"],
    &["sample", "library"],
    &["library", "sample"],
    &["reference", "read-group"],
    &["read-group", "reference"],
    &["library", "reference", "read-group", "sample"],
];

const READS: usize = 6_000;

#[test]
fn a_group_has_the_counts_of_its_reads_alone() {
    let directory = scratch("alone");
    let records = records(READS);
    let path = directory.join("all.sam");
    fs::write(&path, sam(&records.iter().collect::<Vec<_>>())).expect("file written");
    let without = counted(&path, &By::NOTHING, Threads::ONE);

    for keys in KEY_LISTS {
        let what = keys.join(",");
        let by = By::parse(&what).expect("keys");
        let with = counted(&path, &by, Threads::ONE);
        let expected = groups_one_by_one(&directory, &records, keys);
        assert!(expected.len() > 1, "--by {what}: one group is no test");

        let names: Vec<&str> = with.strata.iter().map(|s| s.name.as_str()).collect();
        let mut sorted = names.clone();
        sorted.sort_unstable();
        assert_eq!(
            sorted,
            expected.keys().map(String::as_str).collect::<Vec<_>>(),
            "--by {what}: the groups"
        );
        for stratum in &with.strata {
            assert_eq!(
                stratum.counts.clone().into_full(),
                expected[&stratum.name],
                "--by {what}: counts of {}",
                stratum.name
            );
            assert_eq!(stratum.values.join(";"), stratum.name, "--by {what}");
            assert_eq!(stratum.values.len(), keys.len(), "--by {what}");
        }

        // Everything else is as without groups: the groups add up to all
        // reads, and nothing that is said about the run changes.
        let mut same = with.clone();
        same.by = By::NOTHING;
        same.strata.clear();
        assert_eq!(same, without, "--by {what}: all reads");
    }
}

/// The names of the groups in the order they are written in.
fn names(path: &Path, by: &str) -> Vec<String> {
    counted(path, &By::parse(by).expect("keys"), Threads::ONE)
        .strata
        .into_iter()
        .map(|stratum| stratum.name)
        .collect()
}

#[test]
fn groups_come_in_the_order_of_the_header_and_the_unknown_last() {
    let directory = scratch("order");
    let records = records(READS);
    let path = directory.join("all.sam");
    fs::write(&path, sam(&records.iter().collect::<Vec<_>>())).expect("file written");

    // The reads that are placed nowhere have an `MD` tag, which is all it
    // takes to count them; their reference sequence is not known.
    assert_eq!(names(&path, "reference"), ["chrA", "chr%3BB%25", "*"]);
    assert_eq!(
        names(&path, "read-group"),
        [
            "lane1",
            "lane2",
            "lane3",
            "lane4",
            "bare",
            "odd%3Bname",
            "*"
        ]
    );
    // A value comes where the first read group of the header has it.
    assert_eq!(names(&path, "sample"), ["ind1", "ind2", "50%25 of it", "*"]);
    assert_eq!(names(&path, "library"), ["lib1", "lib2", "%2A", "*"]);
    assert_eq!(
        names(&path, "sample,library"),
        ["ind1;lib1", "ind1;lib2", "ind2;*", "50%25 of it;%2A", "*;*"]
    );
    // The reference sequence comes first in the order only if it is the first
    // key.
    assert_eq!(
        names(&path, "reference,library"),
        [
            "chrA;lib1",
            "chrA;lib2",
            "chrA;%2A",
            "chrA;*",
            "chr%3BB%25;lib1",
            "chr%3BB%25;lib2",
            "chr%3BB%25;%2A",
            "chr%3BB%25;*",
            "*;lib1",
            "*;lib2",
            "*;%2A",
            "*;*"
        ]
    );
    assert_eq!(
        names(&path, "library,reference"),
        [
            "lib1;chrA",
            "lib1;chr%3BB%25",
            "lib1;*",
            "lib2;chrA",
            "lib2;chr%3BB%25",
            "lib2;*",
            "%2A;chrA",
            "%2A;chr%3BB%25",
            "%2A;*",
            "*;chrA",
            "*;chr%3BB%25",
            "*;*"
        ]
    );
}

#[test]
fn threads_and_the_room_they_have_change_no_group() {
    let directory = scratch("threads");
    let records = records(READS / 2);
    let path = directory.join("all.sam");
    fs::write(&path, sam(&records.iter().collect::<Vec<_>>())).expect("file written");

    let mut ways = Vec::new();
    for total in [1, 2, 3, 16] {
        for batch in [1, 7, 512] {
            let threads = Threads::new(total).with_batch(BatchSize::of_records(batch));
            ways.push(threads);
            // Room for nothing, so that every read is handed over on its own;
            // room for a few groups; and room that runs out now and then.
            for room in [0, 2_000, 60_000] {
                ways.push(threads.with_room_for_groups(room));
            }
        }
    }
    for keys in ["reference", "library", "read-group,reference"] {
        let by = By::parse(keys).expect("keys");
        let one = counted(&path, &by, Threads::ONE);
        assert!(one.strata.len() > 1);
        for &threads in &ways {
            assert_eq!(
                counted(&path, &by, threads),
                one,
                "--by {keys} with {threads:?}"
            );
        }
    }
}

/// The entries that are not zero.
fn seen<'a>(sums: &Sums<'a>) -> Sums<'a> {
    sums.iter()
        .filter(|&(_, &n)| n > 0)
        .map(|(key, &n)| (key.clone(), n))
        .collect()
}

/// A table as its header and rows of fields.
fn table(text: &str) -> (Vec<&str>, Vec<Vec<&str>>) {
    let mut lines = text.lines().filter(|line| !line.starts_with('#'));
    let header: Vec<&str> = lines.next().expect("a header line").split('\t').collect();
    let rows = lines.map(|line| line.split('\t').collect()).collect();
    (header, rows)
}

/// The sum of the column `count` per row without its stratum, once for the
/// rows of `all` and once for those of the groups, and the strata with rows.
type Sums<'a> = BTreeMap<Vec<&'a str>, u64>;

fn sums_of(text: &str) -> (Sums<'_>, Sums<'_>, Vec<&str>) {
    let (header, rows) = table(text);
    assert_eq!(header[0], "stratum");
    let count = header
        .iter()
        .position(|&name| name == "count")
        .expect("a column of counts");
    let (mut all, mut groups, mut strata) = (Sums::new(), Sums::new(), Vec::new());
    for row in rows {
        let n: u64 = row[count].parse().expect("a count");
        let key: Vec<&str> = row
            .iter()
            .enumerate()
            .filter(|&(column, _)| column != 0 && column != count)
            .map(|(_, &field)| field)
            .collect();
        let sums = if row[0] == "all" {
            &mut all
        } else {
            &mut groups
        };
        *sums.entry(key).or_default() += n;
        if strata.last() != Some(&row[0]) {
            strata.push(row[0]);
        }
    }
    (all, groups, strata)
}

#[test]
fn the_files_have_the_groups_and_their_rows_add_up_to_all() {
    let directory = scratch("files");
    let records = records(READS);
    let path = directory.join("all.sam");
    fs::write(&path, sam(&records.iter().collect::<Vec<_>>())).expect("file written");
    let by = By::parse("library,reference").expect("keys");
    let with = counted(&path, &by, Threads::ONE);
    let without = counted(&path, &By::NOTHING, Threads::ONE);
    let report = |profile, min_reads_per_stratum| ProfileReport {
        profile,
        input: "all.sam",
        reference: None,
        version: "test",
        min_reads_per_stratum,
        sampling: Sampling::ALL,
        selection: None,
        library: damageprofiler_core::library::Library::default(),
        mask: None,
    };
    let names: Vec<&str> = with.strata.iter().map(|s| s.name.as_str()).collect();
    let reads: Vec<u64> = with.strata.iter().map(|s| s.counts.reads()).collect();

    // A number of reads that some groups have and others do not.
    let mut sorted = reads.clone();
    sorted.sort_unstable();
    let middle = sorted[sorted.len() / 2];
    assert!(sorted[0] < middle, "the groups are all of one size");

    let plain = report(&without, 1);
    for minimum in [0, 1, middle, u64::MAX] {
        let files = report(&with, minimum);
        let in_tables: Vec<&str> = names
            .iter()
            .zip(&reads)
            .filter(|&(_, &reads)| reads >= minimum)
            .map(|(&name, _)| name)
            .collect();
        assert_eq!(files.strata_in_tables(), in_tables.len());
        let mut with_all = vec!["all"];
        with_all.extend(&in_tables);

        for name in [
            "counts.tsv",
            "lengths.tsv",
            "edit_distance.tsv",
            "identity.tsv",
        ] {
            let (text, plain_text) = (
                files.file(name).expect("a file"),
                plain.file(name).expect("a file"),
            );
            let (all, groups, strata) = sums_of(&text);
            assert_eq!(strata, with_all, "{name} with at least {minimum} reads");
            // The rows of all reads are those of a run without groups.
            let (plain_all, plain_groups, _) = sums_of(&plain_text);
            assert!(plain_groups.is_empty());
            assert_eq!(all, plain_all, "{name}: all reads");
            if in_tables.len() == names.len() {
                // A group has no row for a length or a distance that none of
                // its reads has, so rows that are zero for all reads are left
                // out of the comparison.
                assert_eq!(seen(&groups), seen(&all), "{name}: the groups add up");
            }
        }
        for name in ["frequencies.tsv", "composition.tsv"] {
            let text = files.file(name).expect("a file");
            let (_, rows) = table(&text);
            let mut strata: Vec<&str> = rows.iter().map(|row| row[0]).collect();
            strata.dedup();
            assert_eq!(strata, with_all, "{name} with at least {minimum} reads");
            let of_all = |text: &str| -> Vec<String> {
                text.lines()
                    .filter(|line| line.starts_with("all\t"))
                    .map(str::to_owned)
                    .collect()
            };
            assert_eq!(
                of_all(&text),
                of_all(&plain.file(name).expect("a file")),
                "{name}: all reads"
            );
        }

        // Every group is in the list of groups, whatever the tables leave out.
        let text = files.file("strata.tsv").expect("a file");
        let (header, rows) = table(&text);
        assert_eq!(
            header,
            [
                "stratum",
                "library",
                "reference",
                "reads",
                "reads_forward",
                "reads_reverse",
                "mean_edit_distance",
                "mean_identity"
            ]
        );
        let listed: Vec<&str> = rows.iter().map(|row| row[0]).collect();
        let mut every = vec!["all"];
        every.extend(&names);
        assert_eq!(listed, every);
        for row in &rows {
            let number = |column: usize| row[column].parse::<u64>().expect("a number");
            assert_eq!(number(3), number(4) + number(5), "{row:?}");
            if row[0] == "all" {
                assert_eq!((row[1], row[2]), ("all", "all"), "{row:?}");
                assert_eq!(number(3), with.tally.reads);
            } else {
                assert_eq!(format!("{};{}", row[1], row[2]), row[0], "{row:?}");
                let at = names
                    .iter()
                    .position(|&name| name == row[0])
                    .expect("known");
                assert_eq!(number(3), reads[at], "{row:?}");
            }
        }
        let total: u64 = rows[1..]
            .iter()
            .map(|row| row[3].parse::<u64>().expect("a number"))
            .sum();
        assert_eq!(total, with.tally.reads, "the groups have all reads");
        // The mean edit distances of the groups, weighed by their reads, are
        // that of all reads.
        let weighed = |row: &Vec<&str>| {
            row[3].parse::<f64>().expect("a number") * row[6].parse::<f64>().expect("a mean")
        };
        let groups: f64 = rows[1..].iter().map(weighed).sum();
        let all = weighed(&rows[0]);
        assert!((groups - all).abs() <= 1e-9 * all, "{groups} against {all}");
        // The means of each group in the tables are those of its rows in
        // edit_distance.tsv and identity.tsv.
        for (column, name) in [(6, "edit_distance.tsv"), (7, "identity.tsv")] {
            let text = files.file(name).expect("a file");
            let mut sums: BTreeMap<&str, (f64, u64)> = BTreeMap::new();
            for row in table(&text).1 {
                let count: u64 = row[2].parse().expect("a count");
                let sum = sums.entry(row[0]).or_default();
                sum.0 += row[1].parse::<f64>().expect("a value") * count as f64;
                sum.1 += count;
            }
            for row in rows.iter().filter(|row| with_all.contains(&row[0])) {
                match sums.get(row[0]) {
                    Some(&(sum, count)) => {
                        let mean = row[column].parse::<f64>().expect("a mean");
                        let expected = sum / count as f64;
                        assert!(
                            (mean - expected).abs() <= 1e-9 * expected.max(1.0),
                            "{name}: {} has {mean}, its rows {expected}",
                            row[0]
                        );
                    }
                    None => assert_eq!(row[column], "NA", "{name}: {row:?}"),
                }
            }
        }

        // The summary file names the same groups as the tables.
        let json: serde_json::Value =
            serde_json::from_str(&files.file(FILES[0]).expect("a file")).expect("JSON");
        assert_eq!(FILES[0], "damageprofiler-rs.json");
        let in_json: Vec<&str> = json["strata"]
            .as_array()
            .expect("a list of strata")
            .iter()
            .map(|stratum| stratum["name"].as_str().expect("a name"))
            .collect();
        assert_eq!(in_json, with_all, "JSON with at least {minimum} reads");
        assert_eq!(json["strata_counted"], names.len());
        assert_eq!(
            json["settings"]["by"],
            serde_json::json!(["library", "reference"])
        );
        assert_eq!(json["settings"]["min_reads_per_stratum"], minimum);
        let plain_json: serde_json::Value =
            serde_json::from_str(&plain.file(FILES[0]).expect("a file")).expect("JSON");
        assert_eq!(json["strata"][0], plain_json["strata"][0], "all reads");
    }
}

/// What `legacy` gives for each name of a list: what is said about the reads
/// and every file.
fn legacy_groups(path: &Path, names: &[String], threads: Threads) -> Vec<Vec<String>> {
    let mut file = AlignmentFile::open_with(path, threads.unpackers()).expect("a file");
    let groups = legacy::count_groups(&mut file, None, false, Some(names), threads)
        .expect("the reads are counted");
    assert_eq!(groups.len(), names.len());
    groups
        .map(|group| {
            let mut parts = vec![format!(
                "used {} on {:?} recomputed {} skipped {}: {:?}",
                group.used_reads,
                group.reference,
                group.recomputed,
                group.skipped,
                group.skipped_examples
            )];
            let report = group.report("all.sam", 25, "1.1", Compat::Java);
            parts.push(format!("order known: {}", report.order_is_known()));
            for name in legacy::FILES {
                parts.push(report.file(name).expect("a file of the list"));
            }
            parts
        })
        .collect()
}

#[test]
fn a_list_of_names_gives_what_each_name_gives_alone() {
    let directory = scratch("names");
    let records = records(READS / 2);
    let path = directory.join("all.sam");
    fs::write(&path, sam(&records.iter().collect::<Vec<_>>())).expect("file written");

    // A name twice, a name that no reference sequence has, the name of the
    // reads that are placed nowhere, and a reference sequence without reads.
    let names: Vec<String> = [
        "chr;B%",
        "no-such-sequence",
        "chrA",
        "chr;B%",
        "*",
        "chrEmpty",
    ]
    .map(str::to_owned)
    .into();
    let alone: Vec<Vec<String>> = names
        .iter()
        .map(|name| {
            let mut groups = legacy_groups(&path, std::slice::from_ref(name), Threads::ONE);
            assert_eq!(groups.len(), 1);
            groups.remove(0)
        })
        .collect();
    let used = |group: &[String]| !group[0].starts_with("used 0 ");
    assert_eq!(
        alone.iter().map(|group| used(group)).collect::<Vec<_>>(),
        [true, false, true, true, true, false],
        "which names have reads"
    );
    assert_eq!(alone[0], alone[3]);
    assert_ne!(alone[0], alone[2]);

    let mut ways = vec![Threads::ONE];
    for total in [1, 3, 16] {
        let threads = Threads::new(total).with_batch(BatchSize::of_records(7));
        ways.extend([
            threads,
            threads.with_room_for_groups(0),
            threads.with_room_for_groups(100_000),
        ]);
    }
    for threads in ways {
        let together = legacy_groups(&path, &names, threads);
        for (index, (together, alone)) in together.iter().zip(&alone).enumerate() {
            // Not one assertion for all: the files are long.
            for (part, (together, alone)) in together.iter().zip(alone).enumerate() {
                assert_eq!(
                    together, alone,
                    "name {index} ({}), part {part}, with {threads:?}",
                    names[index]
                );
            }
        }
    }
}

/// The summary file gives back the counters it was written from, and the
/// plots and the report drawn from it are those of the run, for groups that
/// were counted on one thread and on three.
#[test]
fn the_summary_file_gives_back_what_the_report_is_drawn_from() {
    let directory = scratch("summary");
    let records = records(READS);
    let path = directory.join("all.sam");
    fs::write(&path, sam(&records.iter().collect::<Vec<_>>())).expect("file written");
    let by = By::parse("library,reference").expect("keys");
    let options = profile::PlotOptions {
        title: "all.sam",
        positions: 25,
        top: None,
    };
    for threads in [Threads::ONE, Threads::new(3)] {
        let counted = counted(&path, &by, threads);
        // A number of reads that some groups have and others do not.
        let mut reads: Vec<u64> = counted.strata.iter().map(|s| s.counts.reads()).collect();
        reads.sort_unstable();
        let middle = reads[reads.len() / 2];
        assert!(reads[0] < middle, "the groups are all of one size");
        for minimum in [1, middle] {
            let report = ProfileReport {
                profile: &counted,
                input: "all.sam",
                reference: None,
                version: "test",
                min_reads_per_stratum: minimum,
                sampling: Sampling::ALL,
                selection: None,
                library: damageprofiler_core::library::Library::default(),
                mask: None,
            };
            let json = report.json();
            let summary = profile::SummaryFile::read(&json).expect("a summary file");
            let all = summary.all();
            assert_eq!(all.reads, counted.tally.reads);
            assert_eq!(all.counts, counted.tally.counts);
            assert_eq!(all.lengths, counted.tally.lengths);
            assert_eq!(all.edit_distances, counted.tally.edit_distances);
            assert_eq!(summary.plots(&options), report.plots(&options));
            let page = report.html(&options);
            assert!(summary.html(&options, "test") == page);
            // Drawn by another version, the page says which.
            let other = summary.html(&options, "other");
            assert!(other.contains(
                "Counted by damageprofiler-rs test with <code>profile</code>, drawn by \
                 damageprofiler-rs other with <code>report</code>."
            ));
            assert!(
                other.contains("<meta name=\"generator\" content=\"damageprofiler-rs other\"/>")
            );
        }
    }
}
