//! The result of a run does not depend on the number of threads.
//!
//! `legacy::count_with` and `profile::count_with` are run on one thread and
//! then with other numbers of threads and other batch sizes, and everything
//! they return has to be equal: counters, the order in which read lengths were
//! first seen, the lists of reads, and the error if the run fails.
//!
//! Three kinds of input: every fixture with every reference file, with batches
//! of a few records so that sixty reads make many batches; a BAM file of
//! 20,000 made-up reads with the batch size of a real run; and that file cut
//! off or damaged.

mod common;

use std::fs;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use common::{many_reads, write_bam, write_cram, write_reference};
use damageprofiler_core::legacy::{self, Compat, FILES};
use damageprofiler_core::pool::Threads;
use damageprofiler_core::profile;
use damageprofiler_core::record::Record;
use damageprofiler_core::reference::{IndexedFasta, ReferenceProvider};
use damageprofiler_core::source::{AlignmentFile, BatchSize, RawRecords, RecordSource};

fn fixtures() -> PathBuf {
    common::repository().join("tests/fixtures")
}

/// The files of a directory with one of the extensions, sorted.
fn files_of(directory: &Path, extensions: &[&str]) -> Vec<PathBuf> {
    let mut files: Vec<PathBuf> = fs::read_dir(directory)
        .expect("a directory")
        .map(|entry| entry.expect("an entry").path())
        .filter(|path| {
            path.extension()
                .and_then(|extension| extension.to_str())
                .is_some_and(|extension| extensions.contains(&extension))
        })
        .collect();
    files.sort();
    files
}

/// Every SAM, BAM and CRAM fixture.
fn alignment_fixtures() -> Vec<PathBuf> {
    let mut files = files_of(&fixtures(), &["sam"]);
    files.extend(files_of(&fixtures().join("bam"), &["bam"]));
    files.extend(files_of(&fixtures().join("cram"), &["cram"]));
    assert!(files.len() > 50, "only {} fixtures", files.len());
    files
}

/// A reference as the runs take it: the input gets it too, which a CRAM file
/// needs.
type Reference = Arc<dyn ReferenceProvider>;

fn reference(path: &Path) -> Reference {
    Arc::new(IndexedFasta::open(path).expect("a reference"))
}

/// A fresh directory for one test.
fn scratch(test: &str) -> PathBuf {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("threads")
        .join(test);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old directory removed");
    }
    fs::create_dir_all(&directory).expect("directory");
    directory
}

/// Other ways to do the work than one thread with the usual batches: small
/// batches on one thread, and several threads with batches of several sizes.
fn other_ways(small_batches: bool) -> Vec<Threads> {
    let mut ways = Vec::new();
    if small_batches {
        for (total, records) in [(1, 1), (1, 5), (2, 1), (3, 4), (16, 1), (16, 7)] {
            ways.push(Threads::new(total).with_batch(BatchSize::of_records(records)));
        }
    } else {
        ways.push(Threads::ONE.with_batch(BatchSize::of_records(100)));
    }
    ways.extend([2, 16].map(Threads::new));
    ways
}

/// Everything a legacy run gives, in a form that can be compared: per group
/// its name, the ten files and what is reported about its reads; or the error.
fn legacy_result(
    path: &Path,
    reference: Option<&Reference>,
    only_merged: bool,
    species: Option<&[String]>,
    threads: Threads,
) -> Result<Vec<String>, String> {
    let mut file =
        AlignmentFile::open_with(path, threads.unpackers()).map_err(|error| error.to_string())?;
    if let Some(reference) = reference {
        file.set_reference(Arc::clone(reference));
    }
    let reference = reference.map(|reference| &**reference);
    let counted = legacy::count_with(&mut file, reference, only_merged, species, threads);
    let cut = file.sign_of_a_cut();
    let groups = counted.map_err(|error| format!("{error}; cut: {cut:?}"))?;
    let mut parts = vec![format!("cut: {cut:?}")];
    for group in &groups {
        parts.push(format!(
            "{:?} used {} on {:?} recomputed {} skipped {}: {:?}",
            group.species,
            group.used_reads,
            group.reference,
            group.recomputed,
            group.skipped,
            group.skipped_examples
        ));
        let report = group.report("input.bam", 25, "1.1", Compat::Java);
        parts.push(format!("order known: {}", report.order_is_known()));
        for name in FILES {
            parts.push(report.file(name).expect("a file of the list"));
        }
    }
    Ok(parts)
}

fn profile_result(
    path: &Path,
    reference: Option<&Reference>,
    threads: Threads,
) -> Result<(profile::Profile, Option<&'static str>), String> {
    let mut file =
        AlignmentFile::open_with(path, threads.unpackers()).map_err(|error| error.to_string())?;
    if let Some(reference) = reference {
        file.set_reference(Arc::clone(reference));
    }
    let reference = reference.map(|reference| &**reference);
    let counted = profile::count_with(&mut file, reference, 25, threads);
    let cut = file.sign_of_a_cut();
    counted
        .map(|profile| (profile, cut))
        .map_err(|error| format!("{error}; cut: {cut:?}"))
}

/// Runs both commands on `path` in every way and compares with one thread.
/// Returns how many of the runs on one thread ended with an error.
fn compare(
    path: &Path,
    reference: Option<&Reference>,
    species: Option<&[String]>,
    ways: &[Threads],
    what: &str,
) -> usize {
    let mut errors = 0;
    for only_merged in [false, true] {
        let expected = legacy_result(path, reference, only_merged, species, Threads::ONE);
        errors += usize::from(expected.is_err());
        for &threads in ways {
            let found = legacy_result(path, reference, only_merged, species, threads);
            assert!(
                found == expected,
                "legacy, {what}, only merged {only_merged}, {threads:?}:\n{}\nwith one thread:\n{}",
                first_difference(&found, &expected),
                first_difference(&expected, &found),
            );
        }
    }
    let expected = profile_result(path, reference, Threads::ONE);
    errors += usize::from(expected.is_err());
    for &threads in ways {
        let found = profile_result(path, reference, threads);
        assert!(
            found == expected,
            "profile, {what}, {threads:?}:\n{found:?}\nwith one thread:\n{expected:?}"
        );
    }
    errors
}

/// The first part of a result that the other result does not have in that place.
fn first_difference(
    result: &Result<Vec<String>, String>,
    other: &Result<Vec<String>, String>,
) -> String {
    match (result, other) {
        (Ok(parts), Ok(others)) => parts
            .iter()
            .enumerate()
            .find(|(index, part)| others.get(*index) != Some(part))
            .map_or_else(|| "(a part less)".to_owned(), |(_, part)| part.clone()),
        (Ok(_), Err(_)) => "(no error)".to_owned(),
        (Err(error), _) => format!("error: {error}"),
    }
}

/// The reference names of a file's header, or none if it does not open.
fn reference_names(path: &Path) -> Vec<String> {
    AlignmentFile::open(path).map_or_else(
        |_| Vec::new(),
        |file| {
            file.header()
                .references
                .iter()
                .map(|reference| String::from_utf8_lossy(&reference.name).into_owned())
                .collect()
        },
    )
}

#[test]
fn every_fixture_with_every_reference() {
    let fastas = files_of(&fixtures(), &["fa"]);
    assert!(fastas.len() >= 4, "only {} references", fastas.len());
    let ways = other_ways(true);
    let (mut runs, mut errors) = (0, 0);
    for path in alignment_fixtures() {
        let mut names = reference_names(&path);
        names.push("not in the header".to_owned());
        names.reverse();
        let mut references: Vec<Option<Reference>> = vec![None];
        references.extend(fastas.iter().map(|fasta| Some(reference(fasta))));
        for (index, fasta) in references.iter().enumerate() {
            let provider = fasta.as_ref();
            for species in [None, Some(names.as_slice())] {
                let what = format!(
                    "{} with reference {index}, species {}",
                    path.display(),
                    species.is_some()
                );
                errors += compare(&path, provider, species, &ways, &what);
                runs += 3;
            }
        }
    }
    // Both kinds of outcome are among them, so both are compared.
    assert!(errors > 20, "only {errors} runs with an error");
    assert!(
        runs - errors > 100,
        "only {} runs without an error",
        runs - errors
    );
}

/// 20,000 made-up reads as record lines.
fn many() -> Vec<String> {
    many_reads::records(20_000)
}

#[test]
fn a_file_of_many_batches() {
    let directory = scratch("many");
    let lines = many();
    let species: Vec<String> = ["chrB", "chrA"].map(str::to_owned).into();
    let ways = other_ways(false);

    let bam = directory.join("many.bam");
    write_bam(&bam, &many_reads::sam(&lines));
    // Larger than one BGZF block by far, so several threads unpack it in turns.
    assert!(fs::metadata(&bam).expect("the file").len() > 1_000_000);
    let sam = directory.join("many.sam");
    fs::write(&sam, many_reads::sam(&lines)).expect("file written");

    for path in [&bam, &sam] {
        for species in [None, Some(species.as_slice())] {
            let errors = compare(path, None, species, &ways, &path.display().to_string());
            assert_eq!(errors, 0, "{}", path.display());
        }
    }
    // The reads are worth the comparison: `legacy` keeps the order of many
    // lengths, and both formats give the same result.
    let of = |path: &Path| legacy_result(path, None, false, None, Threads::ONE).expect("a result");
    assert_eq!(of(&bam), of(&sam));
    let lengths = of(&bam)[3].lines().count();
    assert!(lengths > 200, "only {lengths} lines in lgdistribution.txt");
}

/// 12,000 reads in two containers of a CRAM file, as noodles writes them
/// against a made-up reference, which most of their bases do not agree with.
/// The reads have no `MD` and `NM`, which CRAM writers leave out as a rule, so
/// every base of the reference comes from the FASTA file, for the BAM file of
/// the same reads as well.
#[test]
fn a_cram_file_of_several_containers() {
    let directory = scratch("cram");
    let fasta = directory.join("reference.fa");
    write_reference(&fasta, &many_reads::REFERENCES);
    let lines: Vec<String> = many_reads::records(12_000)
        .iter()
        .map(|line| {
            let line = line.rsplitn(3, '\t').nth(2).expect("two tags").to_owned();
            // The writer of noodles cannot write a read that reaches beyond
            // the end of its reference sequence; such reads are in the
            // fixtures, written by samtools.
            let fields: Vec<&str> = line.split('\t').collect();
            let length = many_reads::REFERENCES
                .iter()
                .find(|(name, _)| *name == fields[2])
                .expect("a reference of the header")
                .1;
            let position: u64 = fields[3].parse().expect("a position");
            if position + fields[9].len() as u64 + 2 > length {
                many_reads::with_field(&line, 3, "1000")
            } else {
                line
            }
        })
        .collect();
    let text = many_reads::sam(&lines);
    let cram = directory.join("many.cram");
    write_cram(&cram, &text, &fasta);
    let bam = directory.join("many.bam");
    write_bam(&bam, &text);

    let reference = reference(&fasta);
    // With a thread kept for unpacking blocks, of which there are none, and
    // without, as the program runs it.
    let ways = [
        Threads::new(2),
        Threads::new(3).all_counting(),
        Threads::new(16).all_counting(),
    ];
    assert_eq!(compare(&cram, Some(&reference), None, &ways, "CRAM"), 0);
    let species: Vec<String> = ["chrB", "chrA"].map(str::to_owned).into();
    let groups = |threads| {
        legacy_result(&cram, Some(&reference), false, Some(&species), threads).expect("a result")
    };
    assert_eq!(
        groups(Threads::new(16).all_counting()),
        groups(Threads::ONE)
    );
    // Both formats give the same result, and there is something to compare.
    let legacy = |path: &Path| {
        legacy_result(path, Some(&reference), false, None, Threads::ONE).expect("a result")
    };
    assert_eq!(legacy(&cram), legacy(&bam));
    let profile = |path: &Path| {
        profile_result(path, Some(&reference), Threads::new(16).all_counting()).expect("a result")
    };
    let (counted, cut) = profile(&cram);
    assert_eq!((&counted, cut), (&profile(&bam).0, None));
    assert!(counted.used() > 10_000, "{} reads", counted.used());

    // Without the reference there is no first record, on any number of threads.
    assert_eq!(
        compare(&cram, None, None, &ways, "CRAM without reference"),
        3
    );
    let stopped = profile_result(&cram, None, Threads::new(16)).expect_err("it stops");
    assert!(
        stopped.contains("cannot read record 1: the CRAM file stores"),
        "{stopped}"
    );
}

#[test]
fn reads_that_are_skipped_or_stop_the_run() {
    let directory = scratch("skipped");
    let ways = other_ways(false);
    let lines = many();

    // An MD tag that does not fit its read, in many places: `profile` skips
    // these reads and names the first ten, `legacy` stops at the first.
    let mut unusable = lines.clone();
    // The names of those that `profile` gets to: it leaves out a duplicate
    // before it looks at its MD tag.
    let mut spoiled = Vec::new();
    for (index, line) in unusable.iter_mut().enumerate() {
        if index % 487 == 100 {
            *line = many_reads::with_field(line, 12, "MD:Z:7");
            spoiled.extend(many_reads::counted_name(line).map(str::to_owned));
        }
    }
    let path = directory.join("unusable_md.bam");
    write_bam(&path, &many_reads::sam(&unusable));
    assert_eq!(compare(&path, None, None, &ways, "unusable MD tags"), 2);
    let (counted, _) = profile_result(&path, None, Threads::new(16)).expect("profile skips them");
    assert!(spoiled.len() > 30, "only {} spoiled reads", spoiled.len());
    assert_eq!(counted.skipped.iter().sum::<u64>(), spoiled.len() as u64);
    // The first ten of them are named, in the order of the input.
    assert_eq!(counted.skipped_examples.len(), 10);
    for (example, name) in counted.skipped_examples.iter().zip(&spoiled) {
        assert!(
            example.starts_with(&format!("{name}:")),
            "{example} is not {name}"
        );
    }
    let stopped = legacy_result(&path, None, false, None, Threads::new(16)).expect_err("it stops");
    assert!(stopped.contains("read100:"), "{stopped}");

    // Reads for which the reference has no usable bases either: `legacy`
    // skips them as the Java tool does. It counts them all and names ten.
    let fixture = fs::read_to_string(fixtures().join("no_md_all_skipped.sam")).expect("a fixture");
    let (head, reads): (Vec<&str>, Vec<&str>) =
        fixture.lines().partition(|line| line.starts_with('@'));
    let mut text = head.join("\n") + "\n";
    let mut names = Vec::new();
    for copy in 0..700 {
        for read in &reads {
            let name = format!("{}_{copy}", read.split('\t').next().expect("a name"));
            text.push_str(&many_reads::with_field(read, 0, &name));
            text.push('\n');
            names.push(name);
        }
    }
    let path = directory.join("skipped.sam");
    fs::write(&path, text).expect("file written");
    let masked = reference(&fixtures().join("masked.fa"));
    let provider = Some(&masked);
    compare(
        &path,
        provider,
        None,
        &ways,
        "reads without usable reference bases",
    );
    let mut file = AlignmentFile::open_with(&path, 0).expect("the file opens");
    let groups = legacy::count_with(&mut file, Some(&*masked), false, None, Threads::new(16))
        .expect("the reads are skipped");
    assert_eq!(groups[0].skipped, names.len() as u64);
    assert_eq!(groups[0].recomputed, names.len() as u64);
    assert_eq!(groups[0].skipped_examples, names[..10]);
    assert_eq!(groups[0].tally.reads, 0);

    // No MD tag at all, in two places far apart: both commands stop at the first.
    let mut without = lines.clone();
    for index in [6_000, 6_001, 15_000] {
        let line = without[index]
            .rsplit_once('\t')
            .expect("the MD tag is the last field")
            .0;
        // Named as a merged read, so that it also counts with `-only_merged`.
        without[index] = many_reads::with_field(line, 0, &format!("M_bare{index}"));
    }
    let path = directory.join("no_md.bam");
    write_bam(&path, &many_reads::sam(&without));
    assert_eq!(compare(&path, None, None, &ways, "reads without MD tag"), 3);
    let stopped = profile_result(&path, None, Threads::new(16)).expect_err("it stops");
    assert!(stopped.contains("M_bare6000:"), "{stopped}");
}

#[test]
fn a_file_that_was_cut_off_or_damaged() {
    let directory = scratch("damaged");
    let ways = other_ways(false);
    let whole = directory.join("whole.bam");
    write_bam(&whole, &many_reads::sam(&many()));
    let bytes = fs::read(&whole).expect("the file");

    let mut cases: Vec<(String, Vec<u8>)> = Vec::new();
    // Cut off: in the first block, in the middle of the file, in the last
    // block of data, and after it, where only the end-of-file block is missing.
    for length in [
        10,
        1_000,
        bytes.len() / 2,
        bytes.len() - 100,
        bytes.len() - 28,
    ] {
        cases.push((format!("cut at {length}"), bytes[..length].to_vec()));
    }
    // A stretch of zeros in the middle and near the end.
    for at in [bytes.len() / 3, bytes.len() - 5_000] {
        let mut damaged = bytes.clone();
        damaged[at..at + 64].fill(0);
        cases.push((format!("zeros at {at}"), damaged));
    }
    // The file twice: a second header where records are expected.
    cases.push(("twice".to_owned(), [bytes.clone(), bytes.clone()].concat()));

    let mut errors = 0;
    for (index, (what, content)) in cases.iter().enumerate() {
        let path = directory.join(format!("case{index}.bam"));
        fs::write(&path, content).expect("file written");
        errors += compare(&path, None, None, &ways, what);
    }
    // Only the file that lacks nothing but its last block can be counted.
    assert_eq!(errors, 3 * (cases.len() - 1));
    let path = directory.join("case4.bam");
    let (_, cut) = profile_result(&path, None, Threads::new(16)).expect("all records are there");
    assert!(cut.is_some());
}

/// The records of a file read one at a time, or the error with what came before it.
fn one_by_one(path: &Path) -> (Vec<Record>, Option<String>) {
    let mut records = Vec::new();
    let mut file = match AlignmentFile::open(path) {
        Ok(file) => file,
        Err(error) => return (records, Some(error.to_string())),
    };
    let mut record = Record::default();
    loop {
        match file.read_record(&mut record) {
            Ok(true) => records.push(record.clone()),
            Ok(false) => return (records, None),
            Err(error) => return (records, Some(error.to_string())),
        }
    }
}

/// The same from batches of raw records.
fn in_batches(
    path: &Path,
    unpackers: usize,
    size: BatchSize,
) -> (Vec<Record>, Option<String>, usize) {
    let mut records = Vec::new();
    let mut file = match AlignmentFile::open_with(path, unpackers) {
        Ok(file) => file,
        Err(error) => return (records, Some(error.to_string()), 0),
    };
    let mut raw = <AlignmentFile as RecordSource>::Raw::default();
    let mut record = Record::default();
    let mut batches = 0;
    loop {
        let read = file.read_raw(&mut raw, size);
        batches += usize::from(!raw.is_empty());
        for index in 0..raw.len() {
            match raw.decode(index, &mut record) {
                Ok(()) => records.push(record.clone()),
                Err(error) => return (records, Some(error.to_string()), batches),
            }
        }
        match read {
            Ok(true) => {}
            Ok(false) => return (records, None, batches),
            Err(error) => return (records, Some(error.to_string()), batches),
        }
    }
}

#[test]
fn batches_of_raw_records_decode_to_the_records_read_one_by_one() {
    let directory = scratch("raw");
    let mut paths = alignment_fixtures();
    let lines = many_reads::records(3_000);
    let bam = directory.join("many.bam");
    write_bam(&bam, &many_reads::sam(&lines));
    paths.push(bam.clone());
    // A record that cannot be decoded, after many that can.
    let mut broken = lines.clone();
    broken[2_500] = many_reads::with_field(&broken[2_500], 3, "0x10");
    let sam = directory.join("broken.sam");
    fs::write(&sam, many_reads::sam(&broken)).expect("file written");
    paths.push(sam.clone());

    let mut total = 0;
    for path in &paths {
        let expected = one_by_one(path);
        total += expected.0.len();
        for unpackers in [0, 1, 3] {
            for size in [
                BatchSize::of_records(1),
                BatchSize::of_records(3),
                BatchSize::DEFAULT,
                BatchSize {
                    records: 1000,
                    bytes: 300,
                    most: usize::MAX,
                },
            ] {
                let (records, error, _) = in_batches(path, unpackers, size);
                assert!(
                    (&records, &error) == (&expected.0, &expected.1),
                    "{}, {unpackers} unpackers, {size:?}: {} records, {error:?}; one by one {} records, {:?}",
                    path.display(),
                    records.len(),
                    expected.0.len(),
                    expected.1
                );
            }
        }
    }
    assert!(total > 3_000, "only {total} records");
    let (records, error) = one_by_one(&sam);
    assert_eq!(records.len(), 2_500);
    assert!(error.expect("an error").contains("record 2501"));

    // A batch ends with the record that reaches the size in bytes.
    let (records, _, batches) = in_batches(
        &bam,
        0,
        BatchSize {
            records: 1000,
            bytes: 300,
            most: usize::MAX,
        },
    );
    assert!(batches > records.len() / 3 && batches < records.len());
    let (_, _, batches) = in_batches(&bam, 0, BatchSize::of_records(7));
    assert_eq!(batches, 3_000_usize.div_ceil(7));
}
