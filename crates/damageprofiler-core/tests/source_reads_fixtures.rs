//! The SAM and BAM reader against the fixture files.
//!
//! Every SAM fixture is read twice: by [`AlignmentFile`], which uses noodles, and
//! by the small parser in `common`, which splits the text itself. Both must give
//! the same records. The BAM copies of some fixtures, written by samtools, must
//! give those records as well.

mod common;

use std::fs;
use std::io::Cursor;
use std::path::Path;

use damageprofiler_core::record::Record;
use damageprofiler_core::selection::Place;
use damageprofiler_core::source::{
    AlignmentFile, BatchSize, Header, RawRecords, ReadError, RecordSource,
};

fn fixtures() -> std::path::PathBuf {
    common::repository().join("tests/fixtures")
}

fn read_all(path: &Path) -> (Header, Vec<Record>) {
    let mut file = AlignmentFile::open(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut records = Vec::new();
    let mut record = Record::default();
    while file
        .read_record(&mut record)
        .unwrap_or_else(|e| panic!("{}: {e}", path.display()))
    {
        records.push(record.clone());
    }
    (file.header().clone(), records)
}

/// The records as the text says, with bases as a BAM file would store them.
fn from_text(path: &Path) -> (Vec<String>, Vec<Record>) {
    let mut sam = common::read_sam(path);
    for record in &mut sam.records {
        for base in &mut record.sequence {
            *base = if *base == b'.' {
                b'N'
            } else {
                base.to_ascii_uppercase()
            };
        }
    }
    (sam.references, sam.records)
}

fn sam_fixtures() -> Vec<std::path::PathBuf> {
    let mut paths: Vec<_> = fs::read_dir(fixtures())
        .expect("fixture directory")
        .map(|entry| entry.expect("entry").path())
        .filter(|path| path.extension().is_some_and(|e| e == "sam"))
        .collect();
    paths.sort();
    assert!(paths.len() >= 14, "found only {} SAM fixtures", paths.len());
    paths
}

#[test]
fn sam_records_are_what_the_text_says() {
    let mut total = 0;
    for path in sam_fixtures() {
        let (header, records) = read_all(&path);
        let (references, expected) = from_text(&path);
        let names: Vec<String> = header
            .references
            .iter()
            .map(|r| String::from_utf8(r.name.clone()).unwrap())
            .collect();
        assert_eq!(names, references, "{}", path.display());
        assert_eq!(records.len(), expected.len(), "{}", path.display());
        for (record, expected) in records.iter().zip(&expected) {
            assert_eq!(record, expected, "{}: {expected}", path.display());
        }
        total += records.len();
    }
    assert!(total > 100, "only {total} records compared");
}

#[test]
fn bam_records_equal_sam_records() {
    for name in ["flags", "indels", "softclip", "two_refs", "md_shapes"] {
        let (sam_header, sam) = read_all(&fixtures().join(format!("{name}.sam")));
        let (bam_header, bam) = read_all(&fixtures().join(format!("bam/{name}.bam")));
        assert_eq!(bam_header, sam_header, "{name}");
        assert_eq!(bam.len(), sam.len(), "{name}");
        for (bam, sam) in bam.iter().zip(&sam) {
            assert_eq!(bam, sam, "{name}: {sam}");
        }
    }
}

/// A record can be asked where it is aligned before it is decoded, and the
/// answer is what the decoded record says: in every fixture, as SAM and as
/// BAM, with every kind of CIGAR operation, for reads on no sequence and for
/// reads whose alignment covers nothing.
#[test]
fn the_place_of_a_record_is_known_before_it_is_decoded() {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR")).join("places");
    fs::create_dir_all(&directory).expect("directory");
    let odd = "@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:1000\n\
               every_op\t0\tchr2\t11\t30\t2H3S4M1I2D5=1X3N2M1P2S\t*\t0\t0\t\
               ACGTACGTACGTACGTAC\t*\n\
               no_cigar\t0\tchr1\t7\t30\t*\t*\t0\t0\tACGT\t*\n\
               only_clips\t0\tchr1\t7\t30\t4S\t*\t0\t0\tACGT\t*\n\
               placed_unmapped\t4\tchr2\t20\t0\t*\t*\t0\t0\tACGT\t*\n\
               no_position\t0\tchr1\t0\t30\t4M\t*\t0\t0\tACGT\t*\n\
               nowhere\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n";
    let sam = directory.join("odd.sam");
    fs::write(&sam, odd).expect("file written");
    let bam = directory.join("odd.bam");
    common::write_bam(&bam, odd);

    let mut paths = sam_fixtures();
    paths.extend(
        fs::read_dir(fixtures().join("bam"))
            .expect("fixture directory")
            .map(|entry| entry.expect("entry").path())
            .filter(|path| path.extension().is_some_and(|e| e == "bam")),
    );
    paths.extend([sam.clone(), bam.clone()]);
    let mut seen = 0;
    for path in &paths {
        let Ok(mut file) = AlignmentFile::open(path) else {
            continue;
        };
        let mut raw = <AlignmentFile as RecordSource>::Raw::default();
        let mut record = Record::default();
        while let Ok(true) = file.read_raw(&mut raw, BatchSize::of_records(3)) {
            for index in 0..raw.len() {
                let before = raw.place(index);
                if raw.decode(index, &mut record).is_ok() {
                    assert_eq!(
                        before,
                        Some(Place::of(&record)),
                        "{}: {record}",
                        path.display()
                    );
                    seen += 1;
                }
            }
        }
    }
    assert!(seen > 400, "{seen}");
    let on = |reference_id, start, end| Place::On {
        reference_id,
        start,
        end,
    };
    for path in [&sam, &bam] {
        let (_, records) = read_all(path);
        let places: Vec<Place> = records.iter().map(Place::of).collect();
        assert_eq!(
            places,
            [
                // 4M 2D 5= 1X 3N 2M: 17 positions from the eleventh.
                on(1, 10, 27),
                on(0, 6, 7),
                on(0, 6, 7),
                on(1, 19, 20),
                Place::Nowhere,
                Place::Nowhere,
            ],
            "{}",
            path.display()
        );
    }
}

/// A record can be asked for its name before it is decoded, and the name is
/// the one that decoding gives: in every fixture, as SAM and as BAM, and for
/// a record that has none.
#[test]
fn the_name_of_a_record_is_known_before_it_is_decoded() {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR")).join("names");
    fs::create_dir_all(&directory).expect("directory");
    let nameless = "@SQ\tSN:chr1\tLN:1000\n\
                    first\t0\tchr1\t1\t30\t4M\t*\t0\t0\tACGT\tIIII\tMD:Z:4\n\
                    *\t0\tchr1\t5\t30\t4M\t*\t0\t0\tACGT\tIIII\tMD:Z:4\n\
                    *\t16\tchr1\t9\t30\t4M\t*\t0\t0\tACGT\tIIII\tMD:Z:4\n";
    let sam = directory.join("nameless.sam");
    fs::write(&sam, nameless).expect("file written");
    let bam = directory.join("nameless.bam");
    common::write_bam(&bam, nameless);

    let mut paths = sam_fixtures();
    paths.extend(
        fs::read_dir(fixtures().join("bam"))
            .expect("fixture directory")
            .map(|entry| entry.expect("entry").path())
            .filter(|path| path.extension().is_some_and(|e| e == "bam")),
    );
    paths.extend([sam, bam.clone()]);
    let mut seen = 0;
    for path in &paths {
        let Ok(mut file) = AlignmentFile::open(path) else {
            // A fixture that is no alignment file is not this test's matter.
            continue;
        };
        let mut raw = <AlignmentFile as RecordSource>::Raw::default();
        let mut record = Record::default();
        // Small batches, so that the buffers of one are used for the next.
        while let Ok(true) = file.read_raw(&mut raw, BatchSize::of_records(3)) {
            for index in 0..raw.len() {
                let before = raw.name(index).to_vec();
                if raw.decode(index, &mut record).is_ok() {
                    assert_eq!(before, record.name, "{}", path.display());
                    seen += 1;
                }
            }
        }
    }
    assert!(seen > 400, "{seen}");
    let (_, records) = read_all(&bam);
    let names: Vec<&[u8]> = records.iter().map(|record| &record.name[..]).collect();
    assert_eq!(names, [&b"first"[..], b"*", b"*"]);
}

#[test]
fn header_lists_references_with_lengths() {
    let (header, _) = read_all(&fixtures().join("bam/two_refs.bam"));
    let listed: Vec<(&[u8], u64)> = header
        .references
        .iter()
        .map(|r| (r.name.as_slice(), r.length))
        .collect();
    assert_eq!(
        listed,
        [
            (&b"ref1"[..], 400),
            (&b"gi|15826865|ref|NC_002677.1|"[..], 300)
        ]
    );
    assert_eq!(header.reference(Some(1)).map(|r| r.length), Some(300));
    assert_eq!(header.reference(Some(2)), None);
    assert_eq!(header.reference(None), None);
}

#[test]
fn fields_of_special_records() {
    let (_, records) = read_all(&fixtures().join("bam/flags.bam"));
    let unmapped = records
        .iter()
        .find(|r| r.name == b"unmapped")
        .expect("unmapped read");
    assert!(unmapped.flags.is_unmapped());
    assert_eq!((unmapped.reference_id, unmapped.position), (None, None));
    assert!(unmapped.cigar.is_empty());
    assert_eq!(unmapped.sequence.len(), 45);
    assert_eq!(unmapped.md, None);

    let plain = records
        .iter()
        .find(|r| r.name == b"plain")
        .expect("plain read");
    assert_eq!((plain.reference_id, plain.position), (Some(0), Some(10)));
    assert_eq!(plain.mapping_quality, Some(37));
    assert_eq!(plain.md.as_deref(), Some(&b"40"[..]));
    assert_eq!(plain.edit_distance, Some(0));
    // 'I' in the text is Phred 40.
    assert_eq!(plain.qualities, vec![40; 40]);
}

#[test]
fn batches_reuse_their_records_and_end_cleanly() {
    let path = fixtures().join("bam/md_shapes.bam");
    let (_, all) = read_all(&path);
    let mut file = AlignmentFile::open(&path).unwrap();
    let mut batch = Vec::new();
    let mut seen = Vec::new();
    let mut sizes = Vec::new();
    while file.next_batch(&mut batch, 8).unwrap() {
        sizes.push(batch.len());
        seen.extend(batch.iter().cloned());
    }
    assert_eq!(seen, all);
    assert_eq!(sizes, [8, 8, 5]);
    assert!(batch.is_empty());
    // Asking again at the end is not an error.
    assert!(!file.next_batch(&mut batch, 8).unwrap());
}

#[test]
fn format_is_recognised_from_the_content() {
    // A BAM file under a name that says SAM, and SAM text from a stream.
    let bam = fs::read(fixtures().join("bam/softclip.bam")).unwrap();
    let mut from_stream = AlignmentFile::from_reader(Cursor::new(bam)).unwrap();
    let mut record = Record::default();
    assert!(from_stream.read_record(&mut record).unwrap());
    assert_eq!(record.name, b"clip_left_fwd");

    let sam = fs::read(fixtures().join("softclip.sam")).unwrap();
    let mut from_stream = AlignmentFile::from_reader(Cursor::new(sam)).unwrap();
    assert!(from_stream.read_record(&mut record).unwrap());
    assert_eq!(record.name, b"clip_left_fwd");
}

#[test]
fn errors_say_where_reading_failed() {
    let missing = AlignmentFile::open(fixtures().join("no_such_file.bam")).unwrap_err();
    assert!(matches!(missing, ReadError::Open { .. }), "{missing}");

    let cram = AlignmentFile::from_reader(Cursor::new(b"CRAM\x03\x01".to_vec())).unwrap_err();
    assert!(
        matches!(&cram, ReadError::Truncated { what } if what == "the header"),
        "{cram}"
    );

    // A BAM file cut off in the middle of its records.
    let bam = fs::read(fixtures().join("bam/md_shapes.bam")).unwrap();
    let cut = bam[..bam.len() / 2].to_vec();
    let truncated = match AlignmentFile::from_reader(Cursor::new(cut)) {
        Err(error) => error,
        Ok(mut file) => {
            let mut record = Record::default();
            loop {
                match file.read_record(&mut record) {
                    Ok(true) => {}
                    Ok(false) => panic!("a truncated file was read to its end without an error"),
                    Err(error) => break error,
                }
            }
        }
    };
    assert!(
        matches!(&truncated, ReadError::Truncated { what } if what == "record 1"),
        "{truncated}"
    );

    // What cannot be alignments is refused before a parser sees it.
    let open = |bytes: &[u8]| AlignmentFile::from_reader(Cursor::new(bytes.to_vec())).unwrap_err();
    assert!(matches!(open(b""), ReadError::Empty));
    assert!(matches!(
        open(b">chr1\nACGT\n"),
        ReadError::NotAlignments { .. }
    ));
    // gzip, but not the block format of BAM.
    let gzip = [
        0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 3, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    ];
    assert!(matches!(open(&gzip), ReadError::Gzip));
    // A BAM file cut inside the header of its first block.
    assert!(matches!(open(&bam[..17]), ReadError::Truncated { .. }));

    // A file that was read to its end knows whether it ended as it should.
    let read_all = |bytes: &[u8]| -> Option<&'static str> {
        let mut file = AlignmentFile::from_reader(Cursor::new(bytes.to_vec())).unwrap();
        let mut record = Record::default();
        assert_eq!(file.sign_of_a_cut(), None, "before the end");
        while file.read_record(&mut record).unwrap() {}
        file.sign_of_a_cut()
    };
    assert_eq!(read_all(&bam), None);
    assert!(
        read_all(&bam[..bam.len() - 28]).is_some_and(|sign| sign.contains("end-of-file block"))
    );
    let sam = fs::read(fixtures().join("md_shapes.sam")).unwrap();
    assert_eq!(read_all(&sam), None);
    assert!(read_all(&sam[..sam.len() - 1]).is_some_and(|sign| sign.contains("line feed")));

    // A SAM line with a broken field: the third record has a CIGAR that is not one.
    let text = "@SQ\tSN:chr1\tLN:100\n\
                r1\t0\tchr1\t1\t30\t4M\t*\t0\t0\tACGT\tIIII\n\
                r2\t0\tchr1\t2\t30\t4M\t*\t0\t0\tACGT\tIIII\n\
                r3\t0\tchr1\t3\t30\t4Q\t*\t0\t0\tACGT\tIIII\n";
    let mut file = AlignmentFile::from_reader(Cursor::new(text.as_bytes().to_vec())).unwrap();
    let mut record = Record::default();
    assert!(file.read_record(&mut record).unwrap());
    assert!(file.read_record(&mut record).unwrap());
    let broken = file.read_record(&mut record).unwrap_err();
    assert!(
        matches!(broken, ReadError::Record { number: 3, .. }),
        "{broken}"
    );
    assert_eq!(record, Record::default());
}
