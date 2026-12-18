//! Reference lookup through the `.fai` index against the fixture FASTA files.
//!
//! [`IndexedFasta`] and the native rules of [`ReferenceResolver`] are compared
//! with the helpers in `common`, which read the FASTA text line by line and cut
//! the reference under each read from it.

mod common;

use damageprofiler_core::record::Record;
use damageprofiler_core::reference::{IndexedFasta, ReferenceProvider};
use damageprofiler_core::resolve::{Origin, ReferenceResolver, ResolveError};
use damageprofiler_core::source::{AlignmentFile, RecordSource};

#[test]
fn indexed_sequences_equal_the_file_content() {
    let fixtures = common::repository().join("tests/fixtures");
    for (name, sequences) in [
        ("ref1.fa", 1),
        ("chrT.fa", 1),
        ("gi.fa", 1),
        ("masked.fa", 2),
    ] {
        let path = fixtures.join(name);
        let expected = common::read_fasta(&path);
        let fasta = IndexedFasta::open(&path).unwrap();
        assert_eq!(fasta.len(), sequences, "{name}");
        assert_eq!(expected.len(), sequences, "{name}");
        for (sequence_name, sequence) in &expected {
            assert_eq!(
                &*fasta.sequence(sequence_name.as_bytes()).unwrap(),
                sequence.as_slice()
            );
            assert_eq!(
                fasta.length(sequence_name.as_bytes()),
                Some(sequence.len() as u64)
            );
        }
    }
    // two_refs.fa has no index file, so its index is built on opening.
    let path = fixtures.join("two_refs.fa");
    assert!(!fixtures.join("two_refs.fa.fai").exists());
    let fasta = IndexedFasta::open(&path).unwrap();
    for (sequence_name, sequence) in &common::read_fasta(&path) {
        assert_eq!(
            &*fasta.sequence(sequence_name.as_bytes()).unwrap(),
            sequence.as_slice()
        );
    }
}

#[test]
fn native_reference_is_the_fasta_under_the_read() {
    let fixtures = common::repository().join("tests/fixtures");
    let mut compared = 0;
    for (input, reference) in [
        ("basic_chrT_no_md.sam", "chrT.fa"),
        ("gi_no_md.sam", "gi.fa"),
        ("no_md_masked.sam", "masked.fa"),
    ] {
        let sequences = common::read_fasta(&fixtures.join(reference));
        let fasta = IndexedFasta::open(fixtures.join(reference)).unwrap();
        let mut file = AlignmentFile::open(fixtures.join(input)).unwrap();
        let header = file.header().clone();
        let mut resolver = ReferenceResolver::new(&header, Some(&fasta));
        let mut record = Record::default();
        while file.read_record(&mut record).unwrap() {
            let name =
                String::from_utf8(header.reference(record.reference_id).unwrap().name.clone());
            let sequence = &sequences[&name.unwrap()];
            let start = record.position.unwrap() as usize;
            let end = start + record.reference_span() as usize;
            if record.name == b"past_the_end" {
                let error = resolver.native(&record).unwrap_err();
                assert!(
                    matches!(
                        error,
                        ResolveError::PastTheEnd {
                            end: 80,
                            length: 60
                        }
                    ),
                    "{error}"
                );
                continue;
            }
            let (resolved, origin) = resolver.native(&record).unwrap();
            assert_eq!(origin, Origin::Reference, "{input}: {record}");
            assert_eq!(
                resolved.bases,
                common::aligned_reference(&record, sequence),
                "{input}: {record}"
            );
            assert_eq!(
                resolved.before,
                start.checked_sub(1).map(|i| sequence[i]),
                "{input}: {record}"
            );
            assert_eq!(
                resolved.after,
                sequence.get(end).copied(),
                "{input}: {record}"
            );
            compared += 1;
        }
    }
    assert!(compared > 40, "only {compared} reads compared");
}
