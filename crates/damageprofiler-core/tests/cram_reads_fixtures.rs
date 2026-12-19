//! The CRAM reader against the fixture files.
//!
//! The files under `tests/fixtures/cram` were written by samtools from the
//! SAM fixtures (`tests/fixtures/make_cram.sh`), those under
//! `tests/fixtures/cram/others` by other programs
//! (`tests/fixtures/make_cram_others.sh`). A CRAM file must give the records
//! of the SAM file it was written from.

mod common;

use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use damageprofiler_core::record::{CigarKind, CigarOp, Record};
use damageprofiler_core::reference::{IndexedFasta, MemoryReference, ReferenceProvider};
use damageprofiler_core::selection::{Place, Region, Selection};
use damageprofiler_core::source::{
    AlignmentFile, BatchSize, IndexUse, RawRecords, ReadError, RecordSource, ReferenceProblem,
};

fn fixtures() -> PathBuf {
    common::repository().join("tests/fixtures")
}

/// Every file of samtools: its name, the SAM fixture it was written from and
/// the FASTA file it was written against.
const FROM_SAMTOOLS: &[(&str, &str, &str)] = &[
    ("basic.v30", "basic", "ref1.fa"),
    ("basic.v31", "basic", "ref1.fa"),
    ("basic.v31.fast", "basic", "ref1.fa"),
    ("basic.v31.small", "basic", "ref1.fa"),
    ("basic.v31.archive", "basic", "ref1.fa"),
    ("basic.v30.bzip2-lzma", "basic", "ref1.fa"),
    ("basic.slices", "basic", "ref1.fa"),
    ("basic.embedded", "basic", "ref1.fa"),
    ("basic.no_ref", "basic", "ref1.fa"),
    ("basic.store_md", "basic", "ref1.fa"),
    // Two blocks that are packed with LZMA; no reference is needed for it.
    ("long_repeat.v30.lzma", "long_repeat", "ref1.fa"),
    ("flags", "flags", "ref1.fa"),
    ("indels", "indels", "ref1.fa"),
    ("softclip", "softclip", "ref1.fa"),
    ("only_unmapped", "only_unmapped", "ref1.fa"),
    ("header_only", "header_only", "ref1.fa"),
    ("single_fwd", "single_fwd", "ref1.fa"),
    ("single_rev", "single_rev", "ref1.fa"),
    ("gi", "gi", "gi.fa"),
    ("qualities", "qualities", "ref1.fa"),
    ("qualities.v30.small", "qualities", "ref1.fa"),
    ("qualities.v31.archive", "qualities", "ref1.fa"),
    ("beyond_end", "beyond_end", "ref1.fa"),
    ("no_md_masked", "no_md_masked", "masked.fa"),
    ("no_md_masked.embedded", "no_md_masked", "masked.fa"),
    ("md_shapes", "md_shapes", "masked.fa"),
    ("two_refs", "two_refs", "two_refs.fa"),
    ("two_refs.one_slice", "two_refs", "two_refs.fa"),
    ("beyond_ends", "beyond_ends", "two_refs.fa"),
    ("beyond_ends.one_slice", "beyond_ends", "two_refs.fa"),
    ("pairs", "pairs", "two_refs.fa"),
    ("pairs.one_slice", "pairs", "two_refs.fa"),
];

/// The fixtures that other programs wrote copies of, and the FASTA file of
/// each.
const FOR_OTHERS: &[(&str, &str)] = &[
    ("basic", "ref1.fa"),
    ("flags", "ref1.fa"),
    ("indels", "ref1.fa"),
    ("softclip", "ref1.fa"),
    ("qualities", "ref1.fa"),
    ("beyond_end", "ref1.fa"),
    ("beyond_ends", "two_refs.fa"),
    ("two_refs", "two_refs.fa"),
    ("pairs", "two_refs.fa"),
    ("no_md_masked", "masked.fa"),
];

/// The other programs, as `make_cram_others.sh` names them.
const OTHERS: &[&str] = &[
    "samtools-1.3.1",
    "samtools-1.9",
    "samtools-1.10",
    "samtools-1.16.1",
    "picard-2.18.9",
    "picard-2.27.4",
    "picard-3.5.0",
    "scramble-3.0",
    "scramble-3.1",
    "scramble-3.0-bzip2-lzma",
    "scramble-3.1-all",
    "scramble-3.0-no-names",
    "cramtools",
    "cramtools-lossy",
];

fn open(path: &Path, reference: Option<&Path>) -> AlignmentFile {
    let mut file = AlignmentFile::open(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    if let Some(reference) = reference {
        file.set_reference(Arc::new(
            IndexedFasta::open(reference).expect("a reference"),
        ));
    }
    file
}

fn read_all(file: &mut AlignmentFile) -> Result<Vec<Record>, ReadError> {
    let mut records = Vec::new();
    let mut record = Record::default();
    while file.read_record(&mut record)? {
        records.push(record.clone());
    }
    Ok(records)
}

/// What a CRAM file keeps of a record, but for `MD` and `NM`.
///
/// * No mapping quality is stored for an unmapped read.
/// * `=` and `X` in a CIGAR string become `M`.
fn as_cram_keeps_it(mut record: Record) -> Record {
    if record.flags.is_unmapped() {
        record.mapping_quality = None;
    }
    let mut cigar: Vec<CigarOp> = Vec::new();
    for op in &record.cigar {
        let kind = match op.kind {
            CigarKind::SequenceMatch | CigarKind::SequenceMismatch => CigarKind::Match,
            kind => kind,
        };
        match cigar.last_mut() {
            Some(last) if last.kind == kind => last.len += op.len,
            _ => cigar.push(CigarOp::new(kind, op.len)),
        }
    }
    record.cigar = cigar;
    record
}

#[test]
fn cram_records_equal_sam_records() {
    let mut total = 0;
    for &(name, sam, fasta) in FROM_SAMTOOLS {
        // One SAM file is kept compressed, for its size.
        let mut source = fixtures().join(format!("{sam}.sam"));
        if !source.exists() {
            source = fixtures().join(format!("{sam}.sam.gz"));
        }
        let mut from_sam = open(&source, None);
        let expected: Vec<Record> = read_all(&mut from_sam)
            .expect("the SAM fixture")
            .into_iter()
            .map(as_cram_keeps_it)
            .collect();
        // samtools leaves out `MD` and `NM` where they are what the reference
        // gives, unless it is told to keep them or has no reference. Where a
        // tag says something else it is kept: `md_shapes` has such tags.
        let keeps_md = ["basic.store_md", "basic.no_ref"].contains(&name);
        let mut without_md = 0;
        let path = fixtures().join(format!("cram/{name}.cram"));
        let mut file = open(&path, Some(&fixtures().join(fasta)));
        assert_eq!(file.header(), from_sam.header(), "{name}");
        let records = read_all(&mut file).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(records.len(), expected.len(), "{name}");
        for (record, expected) in records.iter().zip(&expected) {
            let mut expected = expected.clone();
            if !keeps_md {
                if record.md.is_none() {
                    without_md += usize::from(expected.md.take().is_some());
                }
                if record.edit_distance.is_none() {
                    expected.edit_distance = None;
                }
            }
            assert_eq!(record, &expected, "{name}: {expected}");
        }
        if name.starts_with("basic.") {
            assert_eq!(without_md == 0, keeps_md, "{name}: {without_md} without MD");
        }
        assert_eq!(file.sign_of_a_cut(), None, "{name}");
        total += records.len();
    }
    assert!(total > 700, "only {total} records compared");
    // Every file of the directory was looked at.
    let files = fs::read_dir(fixtures().join("cram")).expect("the directory");
    let files = files.filter(|entry| {
        let path = entry.as_ref().expect("an entry").path();
        path.extension()
            .is_some_and(|extension| extension == "cram")
    });
    assert_eq!(files.count(), FROM_SAMTOOLS.len());
}

/// Files of older versions of samtools, of htsjdk through Picard and
/// cramtools, and of scramble give the records of the SAM file as well. What
/// a program left out when it wrote is not there, and nothing else differs:
///
/// * `MD` and `NM`, by those that do not keep them.
/// * cramtools without options keeps no qualities.
/// * cramtools writes a base `R` as a difference from the reference, and a
///   difference can only lead to `A`, `C`, `G`, `T` or `N`. cramtools itself
///   reads `C` from its file where the read had `R`.
/// * scramble can leave out the names of the two reads of a pair that are in
///   one slice. They get a name that is theirs alone.
///
/// Among these files are the two kinds that the library does not read as
/// they are: reads beyond the end of their sequence in the files of htsjdk,
/// and the slices for several sequences of Picard 2.18.9 and cramtools, which
/// count their positions from one before the usual place.
#[test]
fn files_of_other_programs_give_the_records_of_the_sam_file() {
    let (mut total, mut renamed) = (0, 0);
    for &(fixture, fasta) in FOR_OTHERS {
        let mut from_sam = open(&fixtures().join(format!("{fixture}.sam")), None);
        let from_sam_records: Vec<Record> = read_all(&mut from_sam)
            .expect("the SAM fixture")
            .into_iter()
            .map(as_cram_keeps_it)
            .collect();
        for &writer in OTHERS {
            let name = format!("{fixture}.{writer}");
            let path = fixtures().join(format!("cram/others/{name}.cram"));
            let mut file = open(&path, Some(&fixtures().join(fasta)));
            assert_eq!(file.header(), from_sam.header(), "{name}");
            let records = read_all(&mut file).unwrap_or_else(|e| panic!("{name}: {e}"));
            assert_eq!(records.len(), from_sam_records.len(), "{name}");
            let mut names: Vec<(&[u8], &[u8])> = Vec::new();
            for (record, in_sam) in records.iter().zip(&from_sam_records) {
                let mut expected = in_sam.clone();
                if record.md.is_none() {
                    expected.md = None;
                }
                if record.edit_distance.is_none() {
                    expected.edit_distance = None;
                }
                if writer == "cramtools-lossy" {
                    expected.qualities.clear();
                }
                if writer.starts_with("cramtools") && expected.name == b"iupac_read_r" {
                    let at = expected.sequence.iter().position(|&base| base == b'R');
                    expected.sequence[at.expect("the base")] = b'C';
                }
                if writer == "scramble-3.0-no-names" && record.name != expected.name {
                    assert!(expected.flags.is_paired(), "{name}: {expected}");
                    names.push((&in_sam.name, &record.name));
                    expected.name.clone_from(&record.name);
                }
                assert_eq!(record, &expected, "{name}: {expected}");
            }
            // The two reads of a pair got one name, and no other read has it.
            for &(was, is) in &names {
                assert!(
                    names
                        .iter()
                        .all(|&(other, name)| (other == was) == (name == is)),
                    "{name}: {} became {}",
                    String::from_utf8_lossy(was),
                    String::from_utf8_lossy(is)
                );
                assert!(from_sam_records.iter().all(|record| record.name != is));
            }
            renamed += names.len();
            assert_eq!(file.sign_of_a_cut(), None, "{name}");
            total += records.len();
        }
    }
    assert!(total > 1900, "only {total} records compared");
    assert!(renamed > 0, "no file without names");
    // Every file of the directory was looked at, but for the one of a version
    // that is not read.
    let files = fs::read_dir(fixtures().join("cram/others")).expect("the directory");
    assert_eq!(files.count(), FOR_OTHERS.len() * OTHERS.len() + 1);
}

/// A record of a CRAM file can be asked where it is aligned before it is
/// decoded, and the answer is what the decoded record says: in every file of
/// every writer.
#[test]
fn the_place_of_a_record_is_known_before_it_is_decoded() {
    let mut files: Vec<(String, &str)> = FROM_SAMTOOLS
        .iter()
        .map(|&(cram, _, fasta)| (format!("cram/{cram}.cram"), fasta))
        .collect();
    for &(fixture, fasta) in FOR_OTHERS {
        for &writer in OTHERS {
            files.push((format!("cram/others/{fixture}.{writer}.cram"), fasta));
        }
    }
    let (mut seen, mut nowhere) = (0, 0);
    for (name, fasta) in files {
        let mut file = open(&fixtures().join(&name), Some(&fixtures().join(fasta)));
        let mut raw = <AlignmentFile as RecordSource>::Raw::default();
        let mut record = Record::default();
        while file
            .read_raw(&mut raw, BatchSize::of_records(7))
            .unwrap_or_else(|e| panic!("{name}: {e}"))
        {
            for index in 0..raw.len() {
                raw.unpack(index).unwrap_or_else(|e| panic!("{name}: {e}"));
                let before = raw.place(index);
                raw.decode(index, &mut record)
                    .unwrap_or_else(|e| panic!("{name}: {e}"));
                assert_eq!(before, Some(Place::of(&record)), "{name}: {record}");
                seen += 1;
                nowhere += usize::from(before == Some(Place::Nowhere));
            }
        }
    }
    assert!(seen > 3000 && nowhere > 500, "{seen} {nowhere}");
}

/// The checksum of the blocks of a CRAM file: CRC-32 as in zlib.
/// The indexes that samtools writes for the CRAM fixtures
/// (`make_cram_indexes.sh`): for the name of a file under `cram/`, the
/// slices that its index names.
fn indexes() -> HashMap<String, Vec<noodles::cram::crai::Record>> {
    let text = fs::read_to_string(fixtures().join("cram/indexes.tsv")).expect("the indexes");
    let mut indexes: HashMap<String, Vec<noodles::cram::crai::Record>> = HashMap::new();
    for line in text.lines().filter(|line| !line.starts_with('#')) {
        let fields: Vec<&str> = line.split('\t').collect();
        let number = |at: usize| -> u64 { fields[at].parse().expect("a number") };
        let slice = noodles::cram::crai::Record::new(
            fields[1].parse::<usize>().ok(),
            noodles::core::Position::new(number(2) as usize),
            number(3) as usize,
            number(4),
            number(5),
            number(6),
        );
        indexes.entry(fields[0].to_owned()).or_default().push(slice);
    }
    indexes
}

/// An index leads to every read of a file, whoever wrote the file: by the
/// first position of the read alone and by its last alone.
///
/// An index of a CRAM file says for every slice what the slice says of
/// itself: its sequence, its first position and how many positions its reads
/// cover. That is not always where the reads are: samtools has a slice end
/// with its sequence when a read reaches past the end of the sequence. Old
/// htsjdk has a slice begin one position before its first read, which loses
/// nothing.
///
/// samtools does not index the files of old htsjdk that have reads of
/// several sequences in a slice, nor two of the files of Picard, so these
/// are not among the files here.
#[test]
fn an_index_leads_to_every_read_of_a_file_of_any_program() {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR")).join("cram-index");
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old directory removed");
    }
    fs::create_dir_all(&directory).expect("directory");
    let mut files: Vec<(String, &str)> = Vec::new();
    for &(fixture, fasta) in FOR_OTHERS {
        for &writer in OTHERS {
            files.push((format!("others/{fixture}.{writer}.cram"), fasta));
        }
    }
    for &(name, _, fasta) in FROM_SAMTOOLS {
        files.push((format!("{name}.cram"), fasta));
    }
    let indexes = indexes();
    let (mut indexed, mut looked_up, mut of_old_htsjdk, mut past_the_end) = (0, 0, 0, 0);
    for (name, fasta) in &files {
        let Some(index) = indexes.get(name) else {
            continue;
        };
        let fasta = fixtures().join(fasta);
        let path = fixtures().join("cram").join(name);
        let copy = directory.join(name.replace('/', "."));
        fs::copy(&path, &copy).expect("a copy");
        let mut beside = copy.clone().into_os_string();
        beside.push(".crai");
        noodles::cram::crai::fs::write(&beside, index).expect("an index");
        indexed += 1;
        of_old_htsjdk += usize::from(name.contains("picard-2.18.9") || name.contains("cramtools"));
        let mut whole = open(&path, Some(&fasta));
        let header = whole.header().clone();
        let all = read_all(&mut whole).unwrap_or_else(|e| panic!("{name}: {e}"));
        for record in &all {
            let Place::On {
                reference_id,
                start,
                end,
            } = Place::of(record)
            else {
                continue;
            };
            let sequence = &header.references[reference_id as usize];
            past_the_end += usize::from(end > sequence.length);
            for position in [start, end - 1] {
                let region = Region {
                    name: sequence.name.clone(),
                    start: position,
                    end: position + 1,
                };
                let selection =
                    Selection::new(&header, None, Some(&[region])).expect("a selection");
                let mut file = open(&copy, Some(&fasta));
                assert!(
                    matches!(file.read_only(&selection), IndexUse::Used { .. }),
                    "{name}"
                );
                let found = read_all(&mut file).unwrap_or_else(|e| panic!("{name}: {e}"));
                assert!(
                    found.contains(record),
                    "{name}: position {position} does not lead to {record}"
                );
                looked_up += 1;
            }
        }
    }
    assert!(indexed > 140, "{indexed} files with an index");
    assert!(of_old_htsjdk >= 12, "{of_old_htsjdk} files of old htsjdk");
    assert!(past_the_end > 20, "{past_the_end} reads past the end");
    assert!(looked_up > 5000, "{looked_up} reads looked up");
}

fn crc32(bytes: &[u8]) -> u32 {
    let mut crc = u32::MAX;
    for &byte in bytes {
        crc ^= u32::from(byte);
        for _ in 0..8 {
            crc = (crc >> 1) ^ (0xedb8_8320 & (crc & 1).wrapping_neg());
        }
    }
    !crc
}

/// A slice for several sequences whose positions count from somewhere else
/// than 0 or -1 is written by no program that is known, and where its reads
/// are cannot be said. It is refused, not read as if it said 0.
#[test]
fn a_slice_for_several_sequences_that_counts_from_elsewhere_is_refused() {
    // As htsjdk writes them: of the last byte only the lower half counts.
    const MINUS_1: [u8; 5] = [0xff, 0xff, 0xff, 0xff, 0xff];
    const MINUS_2: [u8; 5] = [0xff, 0xff, 0xff, 0xff, 0xfe];
    let path = fixtures().join("cram/others/pairs.picard-2.18.9.cram");
    let reference = fixtures().join("two_refs.fa");
    let mut bytes = fs::read(&path).expect("the fixture");
    // The header of the slice: the sequence, -2 for several, and the start.
    // The header of the container before it begins alike, and the file has
    // one container with one slice.
    let content = [MINUS_2, MINUS_1].concat();
    let at = bytes
        .windows(content.len())
        .rposition(|window| window == content)
        .expect("a slice for several sequences that counts from -1");
    // The block begins before that: stored as it is, a slice header, the
    // number 0, and its size twice, in two bytes each. Its checksum follows
    // its content.
    let block = at - 7;
    assert_eq!(bytes[block..block + 3], [0, 2, 0]);
    let size = usize::from(bytes[block + 3] & 0x3f) << 8 | usize::from(bytes[block + 4]);
    let end = at + size;
    assert_eq!(
        bytes[end..end + 4],
        crc32(&bytes[block..end]).to_le_bytes(),
        "the checksum of the block is not where it was looked for"
    );
    // 7 in five bytes.
    bytes[at + 5..at + 10].copy_from_slice(&[0xf0, 0, 0, 0, 7]);
    let checksum = crc32(&bytes[block..end]).to_le_bytes();
    bytes[end..end + 4].copy_from_slice(&checksum);
    let open_bytes = |bytes: &[u8]| {
        let mut file = AlignmentFile::from_reader(std::io::Cursor::new(bytes.to_vec()))
            .expect("a file that opens");
        file.set_reference(Arc::new(
            IndexedFasta::open(&reference).expect("a reference"),
        ));
        file
    };
    let error = read_all(&mut open_bytes(&bytes)).expect_err("an error");
    assert_eq!(
        error.to_string(),
        "cannot read record 1: its slice holds reads of several sequences and has their \
         positions count from 7, which is not provided for"
    );
    // With 0 there the file is read, and has every read one position to the
    // right of where the file with -1 has it.
    bytes[at + 5..at + 10].copy_from_slice(&[0xf0, 0, 0, 0, 0]);
    let checksum = crc32(&bytes[block..end]).to_le_bytes();
    bytes[end..end + 4].copy_from_slice(&checksum);
    let from_zero = read_all(&mut open_bytes(&bytes)).expect("records");
    let from_minus_one = read_all(&mut open(&path, Some(&reference))).expect("records");
    assert_eq!(from_zero.len(), from_minus_one.len());
    let placed = |record: &&Record| record.reference_id.is_some();
    assert!(from_zero.iter().filter(placed).count() > 10);
    for (moved, record) in from_zero
        .iter()
        .zip(&from_minus_one)
        .filter(|(_, r)| placed(r))
    {
        assert_eq!(moved.position, record.position.map(|position| position + 1));
    }
}

/// The records of a file through batches of at most `most` records: the
/// records, and the sizes of the batches.
fn in_batches(file: &mut AlignmentFile, most: usize) -> (Vec<Record>, Vec<usize>) {
    let mut raw = <AlignmentFile as RecordSource>::Raw::default();
    let mut record = Record::default();
    let (mut records, mut sizes) = (Vec::new(), Vec::new());
    while file
        .read_raw(&mut raw, BatchSize::DEFAULT.at_most(most))
        .expect("a batch")
    {
        for index in 0..raw.len() {
            raw.unpack(index).expect("a record that can be had");
            let name = raw.name(index).to_vec();
            raw.decode(index, &mut record).expect("a record");
            assert_eq!(record.name, name);
            records.push(record.clone());
        }
        sizes.push(raw.len());
    }
    (records, sizes)
}

/// A batch is a container, or as much of one as was asked for, and the
/// records are the same however they are handed out.
#[test]
fn batches_of_any_size_give_the_same_records() {
    for &(name, _, fasta) in FROM_SAMTOOLS {
        let path = fixtures().join(format!("cram/{name}.cram"));
        let reference = fixtures().join(fasta);
        let expected = read_all(&mut open(&path, Some(&reference))).expect("records");
        for most in [1, 2, 7, 20, 59, 60, usize::MAX] {
            let (records, sizes) = in_batches(&mut open(&path, Some(&reference)), most);
            assert_eq!(records, expected, "{name}, at most {most}");
            assert!(sizes.iter().all(|&size| size <= most), "{name}: {sizes:?}");
        }
    }
    // 60 reads, seven in a slice and three slices in a container. The size
    // that a batch should have, 512 records or 3 here, does not divide a
    // container; the most that it may have does.
    let path = fixtures().join("cram/basic.slices.cram");
    let reference = fixtures().join("ref1.fa");
    let sizes = |most| in_batches(&mut open(&path, Some(&reference)), most).1;
    assert_eq!(sizes(usize::MAX), [21, 21, 18]);
    assert_eq!(sizes(20), [20, 1, 20, 1, 18]);
    assert_eq!(sizes(10), [10, 10, 1, 10, 10, 1, 10, 8]);
    let mut file = open(&path, Some(&reference));
    let mut raw = <AlignmentFile as RecordSource>::Raw::default();
    assert!(file.read_raw(&mut raw, BatchSize::of_records(3)).unwrap());
    assert_eq!(raw.len(), 21);
    // Nothing is asked for, nothing is read.
    assert!(
        !file
            .read_raw(&mut raw, BatchSize::DEFAULT.at_most(0))
            .unwrap()
    );
    assert!(raw.is_empty());
    assert!(file.read_raw(&mut raw, BatchSize::DEFAULT).unwrap());
    assert_eq!(raw.len(), 21);
}

/// A file with its reference in it, or written without one, needs none.
#[test]
fn a_file_that_holds_its_bases_needs_no_reference() {
    let expected = read_all(&mut open(&fixtures().join("basic.sam"), None)).expect("records");
    for name in ["basic.embedded", "basic.no_ref"] {
        let path = fixtures().join(format!("cram/{name}.cram"));
        let records = read_all(&mut open(&path, None)).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(records.len(), expected.len(), "{name}");
        for (record, expected) in records.iter().zip(&expected) {
            assert_eq!(record.sequence, expected.sequence, "{name}: {expected}");
            assert_eq!(record.cigar, expected.cigar, "{name}: {expected}");
        }
    }
}

fn memory(sequences: &[(&str, &[u8])]) -> Arc<dyn ReferenceProvider> {
    let mut reference = MemoryReference::new();
    for (name, sequence) in sequences {
        reference.insert(name.as_bytes(), sequence);
    }
    Arc::new(reference)
}

fn ref1() -> Vec<u8> {
    let reference = IndexedFasta::open(fixtures().join("ref1.fa")).expect("a reference");
    reference.sequence(b"ref1").expect("the sequence").to_vec()
}

/// Without the reference, with another one or with one that lacks the
/// sequence there are no records, and the error says which of the three it is.
#[test]
fn a_missing_or_wrong_reference_is_an_error_that_says_so() {
    let path = fixtures().join("cram/basic.v30.cram");
    let problem = |reference: Option<Arc<dyn ReferenceProvider>>| {
        let mut file = open(&path, None);
        if let Some(reference) = reference {
            file.set_reference(reference);
        }
        match read_all(&mut file) {
            Err(ReadError::Reference { number: 1, problem }) => problem,
            other => panic!("{other:?}"),
        }
    };
    assert_eq!(problem(None), ReferenceProblem::NotGiven);
    assert_eq!(
        problem(Some(memory(&[("another", b"ACGT")]))),
        ReferenceProblem::NoSuchSequence("ref1".into())
    );
    let mut changed = ref1();
    changed[200] = if changed[200] == b'A' { b'C' } else { b'A' };
    let differs = problem(Some(memory(&[("ref1", &changed)])));
    assert!(
        matches!(&differs, ReferenceProblem::Differs { name, start: 1, end } if name == "ref1" && *end > 300),
        "{differs:?}"
    );
    // Too short is another reference as well.
    let differs = problem(Some(memory(&[("ref1", &ref1()[..100])])));
    assert!(
        matches!(differs, ReferenceProblem::Differs { .. }),
        "{differs:?}"
    );
    // The case of the reference is not a difference: the checksum is that of
    // the uppercase letters.
    let mut file = open(&path, None);
    file.set_reference(memory(&[("ref1", &ref1().to_ascii_lowercase())]));
    let records = read_all(&mut file).expect("records");
    assert_eq!(records.len(), 60);
    assert!(
        records
            .iter()
            .all(|record| record.sequence.iter().all(u8::is_ascii_uppercase))
    );

    // What the messages say.
    let text = |problem: ReferenceProblem| ReadError::Reference { number: 7, problem }.to_string();
    assert_eq!(
        text(ReferenceProblem::NotGiven),
        "cannot read record 7: the CRAM file stores its reads as differences from the \
         reference, and no reference was given"
    );
    let differs = ReferenceProblem::Differs {
        name: "ref1".into(),
        start: 1,
        end: 400,
    };
    assert_eq!(
        text(differs),
        "cannot read record 7: the reference that was given is not the one the CRAM file was \
         written with: the bases of ref1 from position 1 to 400 do not have the checksum in \
         the file"
    );
}

/// The records before the first one that cannot be had are there, in a batch
/// and one by one, and the error names that first one.
#[test]
fn the_records_before_a_slice_that_cannot_be_read_are_there() {
    let path = fixtures().join("cram/basic.slices.cram");
    let expected = read_all(&mut open(&path, Some(&fixtures().join("ref1.fa")))).expect("records");
    // The reads are sorted, and only the last slices reach this base.
    let mut changed = ref1();
    changed[389] = if changed[389] == b'A' { b'C' } else { b'A' };
    let reference = memory(&[("ref1", &changed)]);

    let mut file = open(&path, None);
    file.set_reference(Arc::clone(&reference));
    let mut record = Record::default();
    let mut read = 0;
    let error = loop {
        match file.read_record(&mut record) {
            Ok(true) => {
                assert_eq!(record, expected[read]);
                read += 1;
            }
            Ok(false) => panic!("no error"),
            Err(error) => break error,
        }
    };
    assert!((42..60).contains(&read) && read % 7 == 0, "{read} records");
    assert!(
        matches!(&error, ReadError::Reference { number, problem: ReferenceProblem::Differs { .. } }
            if *number == read as u64 + 1),
        "{error:?}"
    );
    // And again: the error stays.
    assert!(file.read_record(&mut record).is_err());

    let mut file = open(&path, None);
    file.set_reference(reference);
    let mut raw = <AlignmentFile as RecordSource>::Raw::default();
    let mut seen = 0;
    while file
        .read_raw(&mut raw, BatchSize::DEFAULT)
        .expect("a batch")
    {
        for index in 0..raw.len() {
            if seen + index < read {
                raw.unpack(index).expect("a record before the error");
                raw.decode(index, &mut record).expect("a record");
                assert_eq!(record, expected[seen + index]);
            } else {
                // Not one of them can be had, and none has a name.
                let unpacked = raw.unpack(index).expect_err("no record");
                assert!(
                    matches!(unpacked, ReadError::Reference { number, .. } if number > read as u64),
                    "{unpacked:?}"
                );
                assert_eq!(raw.name(index), b"*");
                assert!(raw.decode(index, &mut record).is_err());
            }
        }
        seen += raw.len();
    }
    assert_eq!(seen, 60);
}

/// A reference that fails in the middle of its work.
struct Panics;

impl ReferenceProvider for Panics {
    fn sequence(
        &self,
        _name: &[u8],
    ) -> Result<Arc<[u8]>, damageprofiler_core::reference::ReferenceError> {
        panic!("this is the panic of a test");
    }

    fn length(&self, _name: &[u8]) -> Option<u64> {
        None
    }
}

/// The library panics on some damaged files. That is an input that cannot be
/// read, not the end of the program.
#[test]
fn a_panic_while_a_container_is_unpacked_is_an_error_of_the_input() {
    let mut file = open(&fixtures().join("cram/basic.v31.cram"), None);
    file.set_reference(Arc::new(Panics));
    let error = read_all(&mut file).expect_err("no records");
    assert!(
        matches!(error, ReadError::Record { number: 1, .. }),
        "{error:?}"
    );
    assert_eq!(
        error.to_string(),
        "cannot read record 1: its container is damaged, or made in a way that is not provided \
         for (this is the panic of a test)"
    );
}

#[test]
fn other_versions_than_3_are_refused() {
    let bytes = fs::read(fixtures().join("cram/basic.v30.cram")).expect("the fixture");
    for (major, minor) in [(1, 0), (2, 0), (2, 1), (3, 2), (4, 0)] {
        let mut other = bytes.clone();
        (other[4], other[5]) = (major, minor);
        let error = AlignmentFile::from_reader(std::io::Cursor::new(other)).unwrap_err();
        assert!(
            matches!(error, ReadError::CramVersion { major: a, minor: b } if (a, b) == (major, minor)),
            "{error:?}"
        );
    }
    // A file of version 2.1, as scramble writes it.
    let error = AlignmentFile::open(fixtures().join("cram/others/basic.scramble-2.1.cram"));
    assert!(
        matches!(error, Err(ReadError::CramVersion { major: 2, minor: 1 })),
        "{:?}",
        error.err()
    );
    let error = AlignmentFile::from_reader(std::io::Cursor::new(b"CRAM\x02\x01".to_vec()));
    assert_eq!(
        error.unwrap_err().to_string(),
        "CRAM version 2.1 is not supported, only 3.0 and 3.1. `samtools view -C -o new.cram \
         --output-fmt-option version=3.1` writes such a file"
    );
    let error = AlignmentFile::from_reader(std::io::Cursor::new(b"CRAM\x03".to_vec()));
    assert!(
        matches!(error, Err(ReadError::Truncated { .. })),
        "{error:?}"
    );
}

/// The container without records that closes a CRAM file.
fn closing_container() -> Vec<u8> {
    let bytes = fs::read(fixtures().join("cram/basic.no_ref.cram")).expect("the fixture");
    bytes[bytes.len() - 38..].to_vec()
}

/// The bytes of a fixture with one closing container. The files that went
/// through `samtools reheader` for their header have two.
fn with_one_end(name: &str) -> Vec<u8> {
    let mut bytes = fs::read(fixtures().join(format!("cram/{name}.cram"))).expect("the fixture");
    let end = closing_container();
    while bytes.ends_with(&end) {
        bytes.truncate(bytes.len() - end.len());
    }
    bytes.extend_from_slice(&end);
    bytes
}

/// What a file gives that ends after `len` bytes: the records and the error,
/// and what [`AlignmentFile::sign_of_a_cut`] says afterwards.
fn cut_at(bytes: &[u8], len: usize) -> (usize, Option<ReadError>, Option<&'static str>) {
    let mut file = match AlignmentFile::from_reader(std::io::Cursor::new(bytes[..len].to_vec())) {
        Ok(file) => file,
        Err(error) => return (0, Some(error), None),
    };
    file.set_reference(memory(&[("ref1", &ref1())]));
    let mut record = Record::default();
    let mut read = 0;
    let error = loop {
        match file.read_record(&mut record) {
            Ok(true) => read += 1,
            Ok(false) => break None,
            Err(error) => break Some(error),
        }
    };
    (read, error, file.sign_of_a_cut())
}

/// A file that was cut off between two containers has lost reads and nothing
/// else, which is a warning; anywhere else it cannot be read to its end.
#[test]
fn a_file_that_was_cut_off_is_told_from_a_whole_one() {
    // `samtools reheader` leaves two closing containers, which is a whole
    // file all the same, with both or with one of them.
    let twice = fs::read(fixtures().join("cram/basic.slices.cram")).expect("the fixture");
    let bytes = with_one_end("basic.slices");
    assert_eq!(twice.len(), bytes.len() + 38);
    for file in [&twice, &bytes] {
        let whole = cut_at(file, file.len());
        assert!(matches!(whole, (60, None, None)), "{whole:?}");
    }

    // Without the last container, which has no records.
    let without_end = cut_at(&bytes, bytes.len() - 38);
    assert!(
        matches!(
            without_end,
            (
                60,
                None,
                Some("does not end with the end-of-file container of a CRAM file")
            )
        ),
        "{without_end:?}"
    );

    // Every other length: fewer records or an error, never a panic, and
    // never all the records without a sign.
    let mut clean_ends = Vec::new();
    for len in 0..bytes.len() - 38 {
        let (read, error, sign) = cut_at(&bytes, len);
        match error {
            None => {
                assert!(
                    read < 60 && sign.is_some(),
                    "{len} bytes: {read} records, {sign:?}"
                );
                clean_ends.push((len, read));
            }
            Some(
                ReadError::Truncated { .. } | ReadError::Empty | ReadError::NotAlignments { .. },
            ) => assert!(read < 60, "{len} bytes"),
            Some(error) => panic!("{len} bytes: {error:?}"),
        }
    }
    // Between the header and the first container, and after the first and the
    // second.
    assert_eq!(
        clean_ends.iter().map(|&(_, read)| read).collect::<Vec<_>>(),
        [0, 21, 42]
    );
    // Inside the last container of records, and inside the closing one.
    for len in [
        bytes.len() - 39,
        bytes.len() - 1,
        bytes.len() - 15,
        bytes.len() - 16,
    ] {
        let (read, error, _) = cut_at(&bytes, len);
        assert!(
            matches!(&error, Some(ReadError::Truncated { what }) if what == "the container that begins with record 43" || what == "the container that begins with record 61"),
            "{len} bytes: {read} records, {error:?}"
        );
    }
}

/// Changed bytes in a container are found by the checksums of the format:
/// the run ends with an error, not with other records.
#[test]
fn a_damaged_container_is_an_error() {
    let bytes = with_one_end("basic.v30");
    assert_eq!(cut_at(&bytes, bytes.len()).0, 60);
    // Every byte from the end of the header on. The header is text, and a
    // changed letter in it is another header.
    let records_from = (0..bytes.len())
        .find(|&len| matches!(cut_at(&bytes, len), (0, None, Some(_))))
        .expect("the end of the header");
    assert!(bytes.len() - records_from > 600, "from {records_from}");
    for at in records_from..bytes.len() {
        let mut damaged = bytes.clone();
        damaged[at] ^= 0x20;
        let (read, error, _) = cut_at(&damaged, damaged.len());
        match error {
            Some(ReadError::Record { .. } | ReadError::Truncated { .. }) => {}
            other => panic!("byte {at}: {read} records, {other:?}"),
        }
    }
}

/// Files that noodles writes are read as well: 12,000 made-up reads, which do
/// not agree with their reference in most bases, in two containers.
#[test]
fn files_written_by_noodles_are_read() {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR")).join("cram-noodles");
    fs::create_dir_all(&directory).expect("directory");
    let reference = directory.join("reference.fa");
    common::write_reference(&reference, &common::many_reads::REFERENCES);
    let lines = common::many_reads::records(12_000);
    let text = common::many_reads::sam(&lines);
    let sam = directory.join("many.sam");
    fs::write(&sam, &text).expect("file written");
    let cram = directory.join("many.cram");
    common::write_cram(&cram, &text, &reference);

    let expected: Vec<Record> = read_all(&mut open(&sam, None))
        .expect("the SAM file")
        .into_iter()
        .map(as_cram_keeps_it)
        .collect();
    let records = read_all(&mut open(&cram, Some(&reference))).expect("the CRAM file");
    assert_eq!(records.len(), expected.len());
    for (record, expected) in records.iter().zip(&expected) {
        assert_eq!(record, expected, "{expected}");
    }
    let (in_batches, sizes) = in_batches(&mut open(&cram, Some(&reference)), usize::MAX);
    assert_eq!(in_batches, records);
    assert_eq!(sizes, [10_240, 1_760]);
}
