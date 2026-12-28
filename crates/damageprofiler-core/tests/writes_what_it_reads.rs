//! Writing SAM, BAM and CRAM.
//!
//! The BAM fixtures were written by samtools from the SAM fixtures
//! (`tests/fixtures/make_bam.sh`), so what is written here from the same
//! records has to have the same bytes once unpacked.

mod common;

use std::fs;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use damageprofiler_core::program::{Program, add_program};
use damageprofiler_core::record::{CigarKind, CigarOp, Flags};
use damageprofiler_core::reference::{IndexedFasta, ReferenceProvider};
use damageprofiler_core::sink::{AlignmentWriter, Format, WholeRecord, WriteError, create};
use damageprofiler_core::source::{
    AlignmentFile, BatchSize, RawBatch, RawRecords, RecordSource, ReferenceProblem,
};

fn fixture(name: &str) -> PathBuf {
    common::repository().join("tests/fixtures").join(name)
}

fn reference(name: &str) -> Arc<dyn ReferenceProvider> {
    Arc::new(IndexedFasta::open(fixture(name)).expect("a reference"))
}

/// The header and the records of a file, with all optional fields.
fn read(
    mut file: AlignmentFile,
    reference: Option<Arc<dyn ReferenceProvider>>,
) -> (Vec<u8>, Vec<WholeRecord>) {
    if let Some(reference) = reference {
        file.set_reference(reference);
    }
    file.keep_tags();
    let (mut raw, mut records) = (RawBatch::default(), Vec::new());
    while file
        .read_raw(&mut raw, BatchSize::DEFAULT)
        .expect("records")
    {
        for index in 0..raw.len() {
            let mut whole = WholeRecord::default();
            raw.whole(index, &mut whole).expect("a record");
            records.push(whole);
        }
    }
    (file.header_text(), records)
}

fn open(path: impl AsRef<Path>) -> AlignmentFile {
    AlignmentFile::open(path).expect("a file")
}

/// A place for bytes that can be looked at after the writer is gone.
#[derive(Clone, Default)]
struct Shared(Arc<Mutex<Vec<u8>>>);

impl Write for Shared {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        self.0.lock().unwrap().write(bytes)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

fn written(
    header: &[u8],
    records: &[WholeRecord],
    format: Format,
    reference: Option<Arc<dyn ReferenceProvider>>,
    packers: usize,
) -> Result<Vec<u8>, WriteError> {
    let shared = Shared::default();
    let output = Box::new(shared.clone());
    let mut writer = AlignmentWriter::new(output, format, header, reference, packers)?;
    for record in records {
        writer.write(record)?;
    }
    assert_eq!(writer.records(), records.len() as u64);
    writer.finish()?;
    let bytes = shared.0.lock().unwrap().clone();
    Ok(bytes)
}

fn unpacked(bytes: &[u8]) -> Vec<u8> {
    let mut plain = Vec::new();
    noodles::bgzf::io::Reader::new(bytes)
        .read_to_end(&mut plain)
        .expect("BGZF");
    plain
}

const IN_BOTH: [&str; 8] = [
    "flags",
    "indels",
    "softclip",
    "two_refs",
    "md_shapes",
    "header_only",
    "single_fwd",
    // Every type of an optional field, every operation of a CIGAR string,
    // reads without bases, without qualities, without a place.
    "fields",
];

#[test]
fn sam_and_bam_are_those_of_samtools() {
    for name in IN_BOTH {
        let (sam, bam) = (
            fixture(&format!("{name}.sam")),
            fixture(&format!("bam/{name}.bam")),
        );
        let theirs = unpacked(&fs::read(&bam).expect("a BAM file"));
        // Bases are folded to uppercase and `.` to `N`, by samtools as here.
        let text = String::from_utf8(fs::read(&sam).expect("a SAM file"))
            .unwrap()
            .replace(
                "acccagactaagagtcggttatgagttaatcatacaacctaac",
                "ACCCAGACTAAGAGTCGGTTATGAGTTAATCATACAACCTAAC",
            )
            .replace("AACCTAACTG.CTT", "AACCTAACTGNCTT")
            .into_bytes();
        for path in [&sam, &bam] {
            let (header, records) = read(open(path), None);
            for packers in [0, 3] {
                let ours = written(&header, &records, Format::Bam, None, packers).unwrap();
                assert!(unpacked(&ours) == theirs, "{name} from {path:?}");
            }
            let ours = written(&header, &records, Format::Sam, None, 0).unwrap();
            if name == "fields" {
                // The numbers of the fixture are not written as samtools
                // writes them; the text of those is known.
                let (_, again) = read(
                    AlignmentFile::from_reader(std::io::Cursor::new(ours.clone())).unwrap(),
                    None,
                );
                assert_eq!(again.len(), records.len());
                let ours = String::from_utf8(ours).unwrap();
                assert!(ours.contains(
                    "\tF0:f:0\tF1:f:-0\tF2:f:1\tF3:f:0.1\tF4:f:0.333333\tF5:f:123457\
                     \tF6:f:1.23457e+06\tF7:f:1e-05\tF8:f:0.0001\tF9:f:3.4e+38"
                ));
            } else {
                assert!(ours == text, "{name} from {path:?}");
            }
        }
    }
}

/// The fields of a record, sorted: CRAM keeps the read group in a place of
/// its own, so it comes last.
fn sorted(whole: &WholeRecord) -> Vec<([u8; 2], u8, Vec<u8>)> {
    let mut fields: Vec<_> = whole
        .tags
        .iter()
        .map(|(name, kind, value)| (name, kind, value.to_vec()))
        .collect();
    fields.sort();
    fields
}

#[test]
fn cram_gives_back_what_was_written() {
    for (name, fasta) in [
        ("basic", "ref1.fa"),
        ("flags", "ref1.fa"),
        ("indels", "ref1.fa"),
        ("softclip", "ref1.fa"),
        ("only_unmapped", "ref1.fa"),
        ("header_only", "ref1.fa"),
        ("qualities", "ref1.fa"),
        ("beyond_end", "ref1.fa"),
        ("gi", "gi.fa"),
        ("beyond_ends", "two_refs.fa"),
        ("two_refs", "two_refs.fa"),
        ("pairs", "two_refs.fa"),
        ("md_shapes", "masked.fa"),
        ("no_md_masked", "masked.fa"),
    ] {
        let fasta = reference(fasta);
        let (header, records) = read(open(fixture(&format!("{name}.sam"))), None);
        let write = || written(&header, &records, Format::Cram, Some(Arc::clone(&fasta)), 0);
        let bytes = write().unwrap_or_else(|error| panic!("{name}: {error}"));
        assert!(bytes == write().unwrap(), "{name}: other bytes");
        let file = AlignmentFile::from_reader(std::io::Cursor::new(bytes)).unwrap();
        let (_, again) = read(file, Some(Arc::clone(&fasta)));
        assert_eq!(again.len(), records.len(), "{name}");
        for (before, after) in records.iter().zip(&again) {
            let mut expected = before.record.clone();
            // `=` and `X` are not told from `M`.
            let mut merged: Vec<CigarOp> = Vec::new();
            for mut op in expected.cigar {
                if op.kind.is_aligned() {
                    op.kind = CigarKind::Match;
                }
                match merged.last_mut() {
                    Some(last) if last.kind == op.kind => last.len += op.len,
                    _ => merged.push(op),
                }
            }
            expected.cigar = merged;
            if expected.flags.is_unmapped() {
                expected.mapping_quality = Some(0);
            }
            assert_eq!(after.record, expected, "{name}");
            // `MD` and `NM` are made up if the record had none.
            let mut fields = sorted(after);
            fields.retain(|field| before.tags.has(field.0) || ![*b"MD", *b"NM"].contains(&field.0));
            assert_eq!(fields, sorted(before), "{name} {}", before.record);
        }
    }
}

/// samtools makes up `MD` and `NM` when it reads a CRAM file; the numbers
/// here are those of `samtools view` 1.25.
#[test]
fn a_read_of_a_cram_file_gets_its_differences() {
    let text = |name: &str, fasta: &str, read_name: &str| {
        let (_, records) = read(open(fixture(name)), Some(reference(fasta)));
        let whole = records
            .iter()
            .find(|whole| whole.record.name == read_name.as_bytes())
            .expect("the read");
        let line = written(
            b"@SQ\tSN:a\tLN:400\n@SQ\tSN:b\tLN:400\n",
            std::slice::from_ref(whole),
            Format::Sam,
            None,
            0,
        )
        .unwrap();
        let line = String::from_utf8(line).unwrap();
        let fields: Vec<&str> = line.trim_end().split('\t').collect();
        fields[fields.len() - 2..].join(" ")
    };
    // `N` matches nothing.
    assert_eq!(
        text("cram/no_md_masked.cram", "masked.fa", "n_reference_read_n"),
        "MD:Z:15N0N0N0N18 NM:i:4"
    );
    // What lies past the end of the sequence does not count.
    assert_eq!(
        text("cram/beyond_ends.cram", "two_refs.fa", "beyond_with_n"),
        "MD:Z:20 NM:i:0"
    );
    // Those that were left out are those that the file was made from.
    let (_, stored) = read(open(fixture("basic.sam")), None);
    let (_, made_up) = read(
        open(fixture("cram/basic.v30.cram")),
        Some(reference("ref1.fa")),
    );
    for (stored, made_up) in stored.iter().zip(&made_up) {
        assert_eq!(sorted(stored), sorted(made_up), "{}", stored.record);
    }
    assert!(stored.iter().all(|whole| whole.tags.has(*b"MD")));
    // Slices of several sequences; in those of old Picard versions the
    // library has each position one too high.
    for name in ["beyond_ends", "pairs", "two_refs"] {
        let differences = |file: String| {
            let (_, records) = read(open(fixture(&file)), Some(reference("two_refs.fa")));
            records
                .iter()
                .map(|whole| {
                    let mut fields = sorted(whole);
                    fields.retain(|field| [*b"MD", *b"NM"].contains(&field.0));
                    (whole.record.name.clone(), fields)
                })
                .collect::<Vec<_>>()
        };
        let one = differences(format!("cram/{name}.cram"));
        assert!(one.iter().any(|(_, fields)| fields.len() == 2), "{name}");
        for several in [
            format!("cram/{name}.one_slice.cram"),
            format!("cram/others/{name}.picard-2.18.9.cram"),
            format!("cram/others/{name}.picard-2.27.4.cram"),
            format!("cram/others/{name}.picard-3.5.0.cram"),
        ] {
            assert_eq!(differences(several.clone()), one, "{several}");
        }
    }
}

/// Insertions count for `NM`, a field that is there stays, and a read that is
/// not aligned gets none. The expected text is that of samtools 1.25.
#[test]
fn only_what_is_missing_is_made_up() {
    let sam = "@SQ\tSN:ref1\tLN:400\n\
        ins\t0\tref1\t11\t37\t10M2I8M\t*\t0\t0\tTTTCACGGCGTGTGCCCATT\t*\n\
        placed\t4\tref1\t11\t0\t*\t*\t0\t0\tTTTCACGGCGTGTGCCCATT\t*\n\
        nm\t0\tref1\t11\t37\t20M\t*\t0\t0\tTTTCACGGCGTGTGCCCATT\t*\tNM:i:7\n";
    let from = |bytes: Vec<u8>| AlignmentFile::from_reader(std::io::Cursor::new(bytes)).unwrap();
    let (header, records) = read(from(sam.as_bytes().to_vec()), None);
    let fasta = || Some(reference("ref1.fa"));
    let cram = written(&header, &records, Format::Cram, fasta(), 0).unwrap();
    let (_, again) = read(from(cram), fasta());
    let text = String::from_utf8(written(&header, &again, Format::Sam, None, 0).unwrap()).unwrap();
    let fields: Vec<String> = text
        .lines()
        .skip(1)
        .map(|line| line.split('\t').skip(11).collect::<Vec<_>>().join(" "))
        .collect();
    assert_eq!(
        fields,
        ["MD:Z:12T0G1C0C0A0 NM:i:7", "", "NM:i:7 MD:Z:20"],
        "{text}"
    );
}

/// The text of a BAM header may lack the sequences and end with zeros.
#[test]
fn the_text_of_a_header_is_made_whole() {
    let mut plain = b"BAM\x01\x07\0\0\0@CO\tx\0\0\x01\0\0\0\x05\0\0\0ref1\0".to_vec();
    plain.extend_from_slice(&400_u32.to_le_bytes());
    let mut writer = noodles::bgzf::io::Writer::new(Vec::new());
    writer.write_all(&plain).unwrap();
    let bytes = writer.finish().unwrap();
    let file = AlignmentFile::from_reader(std::io::Cursor::new(bytes)).unwrap();
    assert_eq!(
        String::from_utf8(file.header_text()).unwrap(),
        "@CO\tx\n@SQ\tSN:ref1\tLN:400\n"
    );
}

#[test]
fn the_header_stays_as_it_is_but_for_a_line() {
    let text = fs::read(fixture("fields.sam")).unwrap();
    let end = text.windows(9).position(|at| at == b"\nintegers").unwrap();
    let text = &text[..=end];
    for name in ["fields.sam", "bam/fields.bam"] {
        assert!(open(fixture(name)).header_text() == text, "{name}");
    }
    let with_program = add_program(
        text,
        &Program {
            name: "x".to_owned(),
            version: "1".to_owned(),
            command_line: "x -i a".to_owned(),
        },
    );
    assert_eq!(
        with_program.strip_prefix(text),
        Some(&b"@PG\tID:x\tPN:x\tPP:bwa\tVN:1\tCL:x -i a\n"[..])
    );
    for format in [Format::Sam, Format::Bam] {
        let bytes = written(&with_program, &[], format, None, 0).unwrap();
        let file = AlignmentFile::from_reader(std::io::Cursor::new(bytes)).unwrap();
        assert!(file.header_text() == with_program, "{format:?}");
        assert_eq!(file.header().references.len(), 2);
    }
    // samtools writes the text of a CRAM file as it was, too.
    let cram = open(fixture("cram/header_only.cram")).header_text();
    let sam = open(fixture("header_only.sam")).header_text();
    assert!(cram.starts_with(sam.split(|&byte| byte == b'\n').next().unwrap()));
}

/// More operations than a BAM record has room for go into an optional field.
#[test]
fn a_very_long_cigar_string_is_kept() {
    let mut whole = WholeRecord::default();
    whole.record.name = b"long".to_vec();
    whole.record.reference_id = Some(0);
    whole.record.position = Some(4);
    for _ in 0..40_000 {
        whole.record.cigar.push(CigarOp::new(CigarKind::Match, 1));
        whole
            .record
            .cigar
            .push(CigarOp::new(CigarKind::Insertion, 1));
    }
    whole.record.sequence = b"ACGTA".repeat(16_000);
    whole.tags.set_text(*b"XX", b"kept");
    let header = b"@SQ\tSN:a\tLN:100000\n";
    let bytes = written(header, std::slice::from_ref(&whole), Format::Bam, None, 0).unwrap();
    let plain = unpacked(&bytes);
    assert!(plain.windows(4).any(|at| at == b"CGBI"));
    let file = AlignmentFile::from_reader(std::io::Cursor::new(bytes)).unwrap();
    let (_, again) = read(file, None);
    assert!(again == [whole]);
}

#[test]
fn what_cannot_be_written_is_an_error() {
    let header = b"@SQ\tSN:ref1\tLN:400\n";
    let good = || {
        let mut whole = WholeRecord::default();
        whole.record.name = b"r".to_vec();
        whole.record.flags = Flags(0);
        whole.record.reference_id = Some(0);
        whole.record.position = Some(10);
        whole.record.cigar = vec![CigarOp::new(CigarKind::Match, 4)];
        whole.record.sequence = b"ACGT".to_vec();
        whole
    };
    let refused = |change: &dyn Fn(&mut WholeRecord), format: Format| {
        let mut whole = good();
        change(&mut whole);
        let fasta = Some(reference("ref1.fa"));
        match written(header, &[good(), whole], format, fasta, 0) {
            Err(WriteError::Record { number: 2, why, .. }) => why,
            other => panic!("{other:?}"),
        }
    };
    for format in [Format::Sam, Format::Bam, Format::Cram] {
        for (change, why) in [
            (
                &(|whole: &mut WholeRecord| whole.record.reference_id = Some(1))
                    as &dyn Fn(&mut WholeRecord),
                "not in the header",
            ),
            (&|whole| whole.record.qualities = vec![1], "of qualities"),
            (&|whole| whole.record.sequence.push(b'A'), "CIGAR"),
            (&|whole| whole.record.name = vec![b'n'; 255], "254"),
            (
                &|whole| whole.record.position = Some((1 << 31) - 1),
                "position",
            ),
            (&|whole| whole.record.template_length = 1 << 31, "template"),
        ] {
            let said = refused(change, format);
            assert!(said.contains(why), "{format:?}: {said}");
        }
    }
    let long = |whole: &mut WholeRecord| {
        whole
            .record
            .cigar
            .push(CigarOp::new(CigarKind::Skip, 1 << 28));
    };
    let said = refused(&long, Format::Bam);
    assert!(said.contains("too long for BAM"), "{said}");
    let said = refused(&|whole| whole.record.sequence.clear(), Format::Cram);
    assert!(said.contains("no bases"), "{said}");

    let error = written(header, &[], Format::Cram, None, 0).unwrap_err();
    assert!(matches!(
        error,
        WriteError::Reference(ReferenceProblem::NotGiven)
    ));
    let other = b"@SQ\tSN:other\tLN:400\n";
    let error = written(other, &[], Format::Cram, Some(reference("ref1.fa")), 0).unwrap_err();
    assert!(matches!(
        error,
        WriteError::Reference(ReferenceProblem::NoSuchSequence(name)) if name == "other"
    ));
}

#[test]
fn the_input_is_not_overwritten_and_an_unfinished_file_is_told() {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR")).join("sink");
    fs::create_dir_all(&directory).expect("a directory");
    let input = directory.join("in.sam");
    fs::copy(fixture("basic.sam"), &input).expect("a copy");
    let same = directory.join(".").join("in.sam");
    assert!(matches!(
        create(&same, Some(&input)),
        Err(WriteError::IsInput(_))
    ));
    assert_eq!(
        fs::read(&input).unwrap(),
        fs::read(fixture("basic.sam")).unwrap()
    );
    assert!(matches!(
        create(&directory.join("none/out.bam"), Some(&input)),
        Err(WriteError::Create { .. })
    ));

    let (header, records) = read(open(&input), None);
    for finished in [true, false] {
        let path = directory.join("out.bam");
        let output = create(&path, Some(&input)).expect("a file");
        let mut writer = AlignmentWriter::new(output, Format::Bam, &header, None, 0).unwrap();
        for record in &records {
            writer.write(record).unwrap();
        }
        if finished {
            writer.finish().unwrap();
        } else {
            std::mem::forget(writer);
        }
        let mut file = match AlignmentFile::open(&path) {
            Ok(file) => file,
            Err(_) if !finished => continue,
            Err(error) => panic!("{error}"),
        };
        let mut record = damageprofiler_core::record::Record::default();
        while file.read_record(&mut record).unwrap_or(false) {}
        assert_eq!(file.sign_of_a_cut().is_none(), finished);
    }
}

#[test]
fn the_format_follows_the_name() {
    for (name, format) in [
        ("a.sam", Some(Format::Sam)),
        ("dir.sam/a.b.BAM", Some(Format::Bam)),
        ("a.cram", Some(Format::Cram)),
        ("a.sam.gz", None),
        ("bam", None),
    ] {
        assert_eq!(Format::of(Path::new(name)), format, "{name}");
    }
}
