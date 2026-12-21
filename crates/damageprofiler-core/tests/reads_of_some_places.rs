//! A run on the reads of some reference sequences or regions
//! (`--references`, `--regions`) counts them as a run on a file with those
//! reads alone.
//!
//! Which reads those are is not worked out here: it is what samtools 1.25
//! took from the same file with the same BED file, recorded by
//! `tests/fixtures/make_regions.sh` in `tests/fixtures/regions/expected`. The
//! test writes the reads of such a list into a file of their own, has that
//! file counted without a selection, and holds the run on the whole file
//! against it: the counters, the groups, the reads left out for a flag, the
//! number of records.
//!
//! Each run is made on the reads as SAM, BAM and CRAM, with several numbers
//! of threads and sizes of batches, and on BAM and CRAM also by each kind of
//! index, which has only the parts of the file read that it names
//! (`AlignmentFile::read_only`). An index may change nothing.

mod common;

use std::collections::HashSet;
use std::fs;
use std::io::Read;
use std::num::NonZero;
use std::path::{Path, PathBuf};
use std::time::{Duration, SystemTime};

use damageprofiler_core::filter::ReadFilter;
use damageprofiler_core::grouping::By;
use damageprofiler_core::library::Treatment;
use damageprofiler_core::pool::Threads;
use damageprofiler_core::profile::{self, Emit, Profile, Window};
use damageprofiler_core::record::Record;
use damageprofiler_core::sampling::{Sampling, Subsample};
use damageprofiler_core::selection::{self, Place, Region, Selection};
use damageprofiler_core::source::{AlignmentFile, BatchSize, IndexUse, RawRecords, RecordSource};

fn fixtures() -> PathBuf {
    common::repository().join("tests/fixtures/regions")
}

/// A fresh directory for one test.
fn scratch(test: &str) -> PathBuf {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("places")
        .join(test);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old directory removed");
    }
    fs::create_dir_all(&directory).expect("directory");
    directory
}

/// The reads of the fixture as text: the lines of the header, and the lines
/// of the records.
fn reads() -> (Vec<String>, Vec<String>) {
    let file = fs::File::open(fixtures().join("reads.sam.gz")).expect("the fixture");
    let mut text = String::new();
    noodles::bgzf::io::Reader::new(file)
        .read_to_string(&mut text)
        .expect("text");
    let (header, records) = text
        .lines()
        .map(str::to_owned)
        .partition(|line| line.starts_with('@'));
    (header, records)
}

/// Name and flags of the reads that samtools took, as the fixture lists them.
fn taken_by_samtools(list: &str) -> HashSet<(String, String)> {
    let path = fixtures().join(format!("expected/{list}.txt"));
    fs::read_to_string(&path)
        .unwrap_or_else(|error| panic!("{}: {error}", path.display()))
        .lines()
        .map(|line| {
            let (name, flags) = line.split_once('\t').expect("a name and flags");
            (name.to_owned(), flags.to_owned())
        })
        .collect()
}

/// A SAM file with the header of the fixture and those of its records that
/// samtools took.
fn file_of(directory: &Path, list: &str) -> (PathBuf, usize) {
    let (header, records) = reads();
    let taken = taken_by_samtools(list);
    let kept: Vec<&String> = records
        .iter()
        .filter(|line| {
            let mut fields = line.split('\t');
            let name = fields.next().expect("a name").to_owned();
            let flags = fields.next().expect("flags").to_owned();
            taken.contains(&(name, flags))
        })
        .collect();
    // Every record of the list is a record of the file, and once.
    assert_eq!(kept.len(), taken.len(), "{list}");
    let mut text = header.join("\n");
    for line in &kept {
        text.push('\n');
        text.push_str(line);
    }
    text.push('\n');
    let path = directory.join(format!("{list}.sam"));
    fs::write(&path, text).expect("file written");
    (path, kept.len())
}

fn regions(bed: &str) -> Vec<Region> {
    let path = fixtures().join(format!("{bed}.bed"));
    selection::read_bed(std::io::BufReader::new(
        fs::File::open(&path).expect("the BED file"),
    ))
    .unwrap_or_else(|error| panic!("{}: {error}", path.display()))
}

fn names(names: &[&str]) -> Vec<Vec<u8>> {
    names.iter().map(|name| name.as_bytes().to_vec()).collect()
}

/// The selection of a list of names, a BED file of the fixture, or both.
fn selection_of(file: &AlignmentFile, references: Option<&[&str]>, bed: Option<&str>) -> Selection {
    let references = references.map(names);
    let regions = bed.map(regions);
    Selection::new(file.header(), references.as_deref(), regions.as_deref()).expect("a selection")
}

/// One thread and several, with the usual batches and with small ones.
fn ways() -> Vec<Threads> {
    let mut ways = vec![Threads::ONE, Threads::new(3), Threads::new(16)];
    for (total, records) in [(1, 1), (2, 7), (16, 64)] {
        ways.push(Threads::new(total).with_batch(BatchSize::of_records(records)));
    }
    ways
}

/// Counts the reads of a file, or those of some places. An input that has
/// an index is read by it.
fn counted(
    (path, index): (&Path, bool),
    by: &By,
    sampling: &Sampling,
    references: Option<&[&str]>,
    bed: Option<&str>,
    threads: Threads,
) -> Profile {
    let mut file = AlignmentFile::open_with(path, threads.unpackers()).expect("a file");
    let selection =
        (references.is_some() || bed.is_some()).then(|| selection_of(&file, references, bed));
    if index {
        let selection = selection.as_ref().expect("an index is for a selection");
        let used = file.read_only(selection);
        assert!(
            matches!(used, IndexUse::Used { older: false, .. }),
            "{}: {used:?}",
            path.display()
        );
    }
    profile::count_selected(
        &mut file,
        None,
        Window::new(25, 0),
        by,
        sampling,
        selection.as_ref(),
        None,
        &ReadFilter::DEFAULT,
        // So that the counts of mapDamage and PMDtools are compared too.
        Emit {
            mapdamage: true,
            pmdtools: Some(Treatment::Half),
        },
        threads,
    )
    .unwrap_or_else(|error| panic!("{}: {error}", path.display()))
}

/// The reads of the fixture in each format.
const FORMATS: [&str; 3] = ["reads.sam.gz", "reads.bam", "reads.cram"];

/// Says that a file was changed at `time`.
fn changed(path: &Path, time: SystemTime) {
    fs::File::options()
        .write(true)
        .open(path)
        .and_then(|file| file.set_modified(time))
        .expect("the time of the file is set");
}

/// A copy of a fixture that is as if it were written now. On some systems a
/// copy keeps the time of what it is a copy of, and the fixtures of a
/// checkout have their times in no order; an index has to be no older than
/// its file to be used without a warning.
fn copy(name: &str, to: &Path) {
    fs::copy(fixtures().join(name), to).expect("a copy");
    changed(to, SystemTime::now());
}

/// The reads of the fixture in each format and by each index: what the
/// input is called in a message, where it is, and whether it has an index.
/// A file with an index is a copy in `directory` with that index alone next
/// to it, so that it is the one that is used.
fn inputs(directory: &Path) -> Vec<(String, PathBuf, bool)> {
    let mut inputs: Vec<(String, PathBuf, bool)> = FORMATS
        .iter()
        .map(|format| ((*format).to_owned(), fixtures().join(format), false))
        .collect();
    for (file, index) in [
        ("reads.bam", "reads.bam.bai"),
        ("reads.bam", "reads.bam.csi"),
        ("reads.blocks.bam", "reads.blocks.bam.bai"),
        ("reads.blocks.bam", "reads.blocks.bam.csi"),
        ("reads.cram", "reads.cram.crai"),
        ("reads.slices.cram", "reads.slices.cram.crai"),
    ] {
        let here = directory.join("by").join(index);
        fs::create_dir_all(&here).expect("directory");
        for name in [file, index] {
            copy(name, &here.join(name));
        }
        inputs.push((format!("{file} by {index}"), here.join(file), true));
    }
    inputs
}

/// Names of reference sequences, a BED file, and the list of what samtools
/// took with them.
type Choice = (
    Option<&'static [&'static str]>,
    Option<&'static str>,
    &'static str,
);

/// What is chosen, and the list of what samtools took with it.
const CHOICES: [Choice; 6] = [
    (None, Some("edges"), "edges"),
    (None, Some("scattered"), "scattered"),
    (None, Some("sites"), "sites"),
    (None, Some("wide"), "wide"),
    (Some(&["chrC", "chrB", "chrQ"]), None, "chrB_chrC"),
    (Some(&["chrA"]), Some("edges"), "edges_on_chrA"),
];

/// The edges of a region, read by read: a read is in if its alignment has a
/// position in the region, deleted and skipped positions among them and
/// clipped bases not, and a read without an alignment by the position it is
/// placed at; an unmapped read is one, also when it has a CIGAR string. Of the reads around a region without a position, the one whose
/// alignment goes over the place. The same reads that samtools takes.
#[test]
fn the_reads_at_the_edge_of_a_region_are_those_that_samtools_takes() {
    let expected: Vec<String> = fs::read_to_string(fixtures().join("expected/at_the_edge.txt"))
        .expect("the list")
        .lines()
        .map(str::to_owned)
        .collect();
    assert_eq!(
        expected,
        [
            "skip_over",
            "deletion_reaches",
            "overlaps_by_one",
            "no_cigar_inside",
            "only_clips_inside",
            "unmapped_inside",
            "starts_at_the_last",
            "no_cigar_at_the_last",
            "unmapped_with_cigar_inside",
            "spans_the_place_between"
        ],
        "the fixture is another than the one this test was written for"
    );
    let mut file = AlignmentFile::open(fixtures().join("at_the_edge.sam")).expect("the fixture");
    let regions = selection::read_bed(
        &fs::read(fixtures().join("at_the_edge.bed")).expect("the BED file")[..],
    )
    .expect("regions");
    let selection = Selection::new(file.header(), None, Some(&regions)).expect("a selection");
    let mut raw = <AlignmentFile as RecordSource>::Raw::default();
    let mut record = Record::default();
    let (mut held, mut held_before_decoding, mut seen) = (Vec::new(), Vec::new(), 0);
    while file
        .read_raw(&mut raw, BatchSize::DEFAULT)
        .expect("a batch")
    {
        for index in 0..raw.len() {
            let place = raw.place(index).expect("a place");
            raw.decode(index, &mut record).expect("a record");
            if selection.holds(place) {
                held_before_decoding.push(record.to_string());
            }
            if selection.holds(Place::of(&record)) {
                held.push(record.to_string());
            }
            seen += 1;
        }
    }
    assert_eq!(seen, 22);
    assert_eq!(held, expected);
    assert_eq!(held_before_decoding, expected);
}

/// Read by read: the records that a selection holds are the records that
/// samtools took, in every format.
#[test]
fn the_reads_that_are_held_are_those_that_samtools_took() {
    for (references, bed, list) in CHOICES {
        let taken = taken_by_samtools(list);
        for format in FORMATS {
            let mut file = AlignmentFile::open(fixtures().join(format)).expect("the fixture");
            let selection = selection_of(&file, references, bed);
            let mut record = Record::default();
            let mut held = HashSet::new();
            while file.read_record(&mut record).expect("a record") {
                if selection.holds(Place::of(&record)) {
                    held.insert((record.to_string(), record.flags.0.to_string()));
                }
            }
            let mut only_here: Vec<_> = held.difference(&taken).collect();
            let mut only_samtools: Vec<_> = taken.difference(&held).collect();
            only_here.sort();
            only_samtools.sort();
            assert!(
                only_here.is_empty() && only_samtools.is_empty(),
                "{list}, {format}: held only here {only_here:?}, taken only by samtools \
                 {only_samtools:?}"
            );
        }
    }
}

/// Every choice, from every format, with every way of dividing the work,
/// gives what the file with the chosen reads alone gives.
#[test]
fn the_reads_of_some_places_are_counted_as_a_file_of_those_reads() {
    let directory = scratch("alone");
    let inputs = inputs(&directory);
    for (references, bed, list) in CHOICES {
        let (alone, records) = file_of(&directory, list);
        let expected = counted(
            (&alone, false),
            &By::NOTHING,
            &Sampling::ALL,
            None,
            None,
            Threads::ONE,
        );
        assert_eq!(expected.records, records as u64, "{list}");
        assert!(expected.used() > 50, "{list}: {}", expected.used());
        for (input, path, index) in &inputs {
            for threads in ways() {
                let found = counted(
                    (path, *index),
                    &By::NOTHING,
                    &Sampling::ALL,
                    references,
                    bed,
                    threads,
                );
                assert_eq!(found, expected, "{list}, {input}, {threads:?}");
            }
        }
    }
}

/// The choices differ, and none of them is the whole file: the test above
/// would pass on lists that were all alike.
#[test]
fn the_choices_are_different_ones() {
    let whole = counted(
        (&fixtures().join("reads.bam"), false),
        &By::NOTHING,
        &Sampling::ALL,
        None,
        None,
        Threads::ONE,
    );
    let (_, records) = reads();
    assert_eq!(whole.records, records.len() as u64);
    let mut sizes: Vec<u64> = CHOICES
        .iter()
        .map(|&(references, bed, _)| {
            counted(
                (&fixtures().join("reads.bam"), false),
                &By::NOTHING,
                &Sampling::ALL,
                references,
                bed,
                Threads::ONE,
            )
            .records
        })
        .collect();
    assert!(sizes.iter().all(|&size| size > 0 && size < whole.records));
    sizes.sort_unstable();
    sizes.dedup();
    assert_eq!(sizes.len(), CHOICES.len());
}

/// Groups, a share of the reads and a number of reads are those of the
/// chosen reads: the selection comes first, and the rest is as on a file of
/// its reads.
#[test]
fn groups_and_fewer_reads_are_those_of_the_chosen_reads() {
    let directory = scratch("with");
    let inputs = inputs(&directory);
    let by = By::parse("reference").expect("a key");
    let share = Sampling {
        subsample: Some(Subsample::new(0.4, 11).expect("a fraction")),
        max_reads: None,
    };
    let first = Sampling {
        subsample: None,
        max_reads: NonZero::new(60),
    };
    let both = Sampling {
        subsample: share.subsample,
        max_reads: NonZero::new(25),
    };
    for (references, bed, list) in [CHOICES[0], CHOICES[4], CHOICES[5]] {
        let (alone, _) = file_of(&directory, list);
        for (by, sampling) in [
            (&by, &Sampling::ALL),
            (&By::NOTHING, &share),
            (&By::NOTHING, &first),
            (&by, &both),
        ] {
            let expected = counted((&alone, false), by, sampling, None, None, Threads::ONE);
            if let Some(most) = sampling.max_reads {
                assert_eq!(expected.used(), most.get(), "{list}");
            }
            if sampling.subsample.is_some() {
                assert!(expected.not_sampled > 0, "{list}");
            }
            for (input, path, index) in &inputs {
                for threads in ways() {
                    let found = counted((path, *index), by, sampling, references, bed, threads);
                    assert_eq!(found, expected, "{list}, {input}, {threads:?}");
                }
            }
        }
    }
}

/// Names that the input does not have are told, and choose nothing.
#[test]
fn names_that_the_input_does_not_have_are_told() {
    let file = AlignmentFile::open(fixtures().join("reads.bam")).expect("the fixture");
    let selection = selection_of(&file, Some(&["chrC", "chrB", "chrQ"]), Some("edges"));
    assert_eq!(selection.unknown_references.examples, ["chrQ"]);
    assert_eq!(selection.unknown_in_regions.examples, ["chrZ"]);
    // chrA is not named, and chrD has no region that is left: the regions
    // that count are the one position of chrB and all of chrC.
    assert_eq!(selection.regions(), Some((2, 40_001)));
}

/// What becomes of an index: none for a stream, for SAM text and for a file
/// that has none next to it; one that cannot be the index of the file is
/// told and not used, and so is one that is older than the file, which is
/// used.
#[test]
fn what_becomes_of_an_index_is_told() {
    let directory = scratch("told");
    let put = |name: &str, as_name: &str| {
        copy(name, &directory.join(as_name));
        directory.join(as_name)
    };
    let regions = regions("scattered");
    let ask = |file: &mut AlignmentFile| {
        let selection = Selection::new(file.header(), None, Some(&regions)).expect("a selection");
        let used = file.read_only(&selection);
        let mut record = Record::default();
        let mut held = 0;
        while file.read_record(&mut record).expect("a record") {
            held += u32::from(selection.holds(Place::of(&record)));
        }
        (used, held)
    };

    // A file without an index, SAM text with one next to it, and a stream.
    let bam = put("reads.bam", "alone.bam");
    let (used, held) = ask(&mut AlignmentFile::open(&bam).expect("the file"));
    assert_eq!(used, IndexUse::NoIndex);
    assert_eq!(held, 100);
    let sam = put("reads.sam.gz", "text.sam.gz");
    put("reads.bam.csi", "text.sam.gz.csi");
    let (used, held) = ask(&mut AlignmentFile::open(&sam).expect("the file"));
    assert_eq!((used, held), (IndexUse::NoIndex, 100));
    let stream = fs::File::open(put("reads.bam", "stream.bam")).expect("the file");
    put("reads.bam.bai", "stream.bam.bai");
    let (used, held) = ask(&mut AlignmentFile::from_reader(stream).expect("the stream"));
    assert_eq!((used, held), (IndexUse::NoIndex, 100));

    // An index, under each of the names that it can have.
    for (file, index, as_file, as_index) in [
        ("reads.bam", "reads.bam.bai", "a.bam", "a.bam.bai"),
        ("reads.bam", "reads.bam.bai", "b.bam", "b.bai"),
        ("reads.bam", "reads.bam.csi", "c.bam", "c.bam.csi"),
        ("reads.bam", "reads.bam.csi", "d.bam", "d.csi"),
        ("reads.cram", "reads.cram.crai", "e.cram", "e.cram.crai"),
        ("reads.cram", "reads.cram.crai", "f.cram", "f.crai"),
        // Format and index go by content and by name: not by the name of
        // the file.
        ("reads.cram", "reads.cram.crai", "g", "g.crai"),
        ("reads.bam", "reads.bam.bai", "h.cram", "h.cram.bai"),
    ] {
        let (path, index) = (put(file, as_file), put(index, as_index));
        let (used, held) = ask(&mut AlignmentFile::open(&path).expect("the file"));
        assert_eq!(
            used,
            IndexUse::Used {
                index,
                older: false
            },
            "{as_file}"
        );
        assert_eq!(held, 100, "{as_file}");
    }

    // An index that was written before the file was: used, and told.
    let (path, index) = (
        put("reads.bam", "old.bam"),
        put("reads.bam.bai", "old.bam.bai"),
    );
    changed(&index, SystemTime::now() - Duration::from_secs(3600));
    let (used, held) = ask(&mut AlignmentFile::open(&path).expect("the file"));
    assert_eq!(used, IndexUse::Used { index, older: true });
    assert_eq!(held, 100);

    // An index that cannot be that of the file: not used, with the reason,
    // and the whole file is read.
    for (file, index, as_file, as_index, why) in [
        (
            "reads.bam",
            "edges.bed",
            "x.bam",
            "x.bam.bai",
            "cannot be read: ",
        ),
        (
            "reads.bam",
            "reads.cram.crai",
            "y.bam",
            "y.bam.csi",
            "cannot be read: ",
        ),
        (
            "reads.cram",
            "reads.bam.bai",
            "z.cram",
            "z.cram.crai",
            "cannot be read: ",
        ),
        (
            "reads.bam",
            "one_sequence.bai",
            "w.bam",
            "w.bam.bai",
            "is that of a file with 1 reference sequence, and the input has 4",
        ),
    ] {
        let (path, index) = (put(file, as_file), put(index, as_index));
        let (used, held) = ask(&mut AlignmentFile::open(&path).expect("the file"));
        match used {
            IndexUse::NotUsed {
                index: named,
                why: said,
            } => {
                assert_eq!(named, index, "{as_file}");
                assert!(said.starts_with(why), "{as_file}: {said}");
            }
            other => panic!("{as_file}: {other:?}"),
        }
        assert_eq!(held, 100, "{as_file}");
    }
}
