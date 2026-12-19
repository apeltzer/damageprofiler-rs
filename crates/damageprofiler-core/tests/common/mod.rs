//! Test helpers: a minimal SAM and FASTA reader for the small fixtures.
//!
//! Real file reading goes through the I/O layer; these helpers only serve the
//! tests that run before that layer exists and keep them free of it.

#![allow(
    dead_code,
    reason = "each test file uses a different part of the helpers"
)]

pub mod many_reads;

use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};

use damageprofiler_core::record::{CigarKind, Flags, Record, parse_cigar};
use noodles::sam::alignment::io::Write as _;
use noodles::{bam, sam};

/// Root of the repository.
pub fn repository() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

/// Writes SAM text as a BAM file.
pub fn write_bam(path: &Path, text: &str) {
    let mut reader = sam::io::Reader::new(text.as_bytes());
    let header = reader.read_header().expect("a header");
    let mut writer = bam::io::Writer::new(fs::File::create(path).expect("a new file"));
    writer.write_header(&header).expect("header written");
    for record in reader.record_bufs(&header) {
        writer
            .write_alignment_record(&header, &record.expect("a record"))
            .expect("record written");
    }
    writer.try_finish().expect("file finished");
}

/// A fixture SAM file: reference names in header order and the records.
pub struct Sam {
    pub references: Vec<String>,
    pub records: Vec<Record>,
}

fn optional_position(text: &str) -> Option<u64> {
    let one_based: u64 = text.parse().expect("position");
    one_based.checked_sub(1)
}

pub fn read_sam(path: &Path) -> Sam {
    let text = fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut references = Vec::new();
    let mut records = Vec::new();
    for line in text.lines() {
        if let Some(header) = line.strip_prefix("@SQ\t") {
            let name = header
                .split('\t')
                .find_map(|f| f.strip_prefix("SN:"))
                .expect("SN");
            references.push(name.to_owned());
            continue;
        }
        if line.starts_with('@') || line.is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        assert!(f.len() >= 11, "short SAM line: {line}");
        let reference_id = |name: &str, same_as: Option<u32>| match name {
            "*" => None,
            "=" => same_as,
            name => Some(
                references
                    .iter()
                    .position(|r| r == name)
                    .expect("known reference") as u32,
            ),
        };
        let mut record = Record {
            name: f[0].as_bytes().to_vec(),
            flags: Flags(f[1].parse().expect("flag")),
            reference_id: reference_id(f[2], None),
            position: optional_position(f[3]),
            mapping_quality: Some(f[4].parse().expect("mapq")).filter(|&q| q != 255),
            cigar: parse_cigar(f[5].as_bytes()).expect("cigar"),
            sequence: if f[9] == "*" {
                Vec::new()
            } else {
                f[9].as_bytes().to_vec()
            },
            qualities: if f[10] == "*" {
                Vec::new()
            } else {
                f[10].bytes().map(|q| q - 33).collect()
            },
            mate_position: optional_position(f[7]),
            template_length: f[8].parse().expect("tlen"),
            ..Record::default()
        };
        record.mate_reference_id = reference_id(f[6], record.reference_id);
        for tag in &f[11..] {
            if let Some(md) = tag.strip_prefix("MD:Z:") {
                record.md = Some(md.as_bytes().to_vec());
            } else if let Some(nm) = tag.strip_prefix("NM:i:") {
                record.edit_distance = Some(nm.parse().expect("NM"));
            } else if let Some(rg) = tag.strip_prefix("RG:Z:") {
                record.read_group = Some(rg.as_bytes().to_vec());
            }
        }
        records.push(record);
    }
    Sam {
        references,
        records,
    }
}

/// A FASTA file as name to sequence; the name is the first word of the header line.
pub fn read_fasta(path: &Path) -> HashMap<String, Vec<u8>> {
    let text = fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut sequences = HashMap::new();
    let mut current: Option<String> = None;
    for line in text.lines() {
        if let Some(header) = line.strip_prefix('>') {
            let name = header
                .split_whitespace()
                .next()
                .expect("sequence name")
                .to_owned();
            sequences.insert(name.clone(), Vec::new());
            current = Some(name);
        } else if let Some(name) = &current {
            sequences
                .get_mut(name)
                .expect("current sequence")
                .extend_from_slice(line.trim().as_bytes());
        }
    }
    sequences
}

/// The reference bases under a record, cut from the FASTA sequence: one base
/// per `M`, `=`, `X` and `D` position, nothing for skips.
pub fn aligned_reference(record: &Record, sequence: &[u8]) -> Vec<u8> {
    let mut position = record.position.expect("mapped record") as usize;
    let mut bases = Vec::new();
    for op in &record.cigar {
        let len = op.len as usize;
        if op.kind == CigarKind::Skip {
            position += len;
        } else if op.kind.consumes_reference() {
            bases.extend_from_slice(&sequence[position..position + len]);
            position += len;
        }
    }
    bases
}
