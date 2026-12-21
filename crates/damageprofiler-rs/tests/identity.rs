//! The edit distances and identities of `profile -r` against samtools.
//!
//! `samtools calmd` computes the `NM` tag of each read from the reference,
//! its edit distance: mismatches, inserted and deleted bases. The cases in
//! `tests/golden/samtools/calmd-*` hold its output, recorded from the pinned
//! container. From `NM` and the CIGAR alone, the tests below count what
//! `edit_distance.tsv` and `identity.tsv` have to hold for the reads that
//! `profile` counts: the edit distance, and the identity, the share of the
//! aligned, inserted and deleted bases that are not part of it, in tenths
//! of a percent rounded down.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use assert_cmd::Command;

fn repository() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

/// Flags of the reads that `profile` leaves out unless told otherwise:
/// unmapped, secondary, failing quality checks, duplicate, supplementary.
const EXCLUDED: u16 = 0xF04;

/// Edit distances and identities in tenths of a percent, each with its
/// number of reads.
#[derive(Debug, Default, PartialEq, Eq)]
struct Histograms {
    edit_distances: BTreeMap<u32, u64>,
    identities: BTreeMap<String, u64>,
}

/// The histograms as samtools' `NM` tags give them, for the reads that
/// `profile` counts.
fn from_samtools(case: &str) -> (Histograms, u64) {
    let path = repository()
        .join("tests/golden/samtools")
        .join(case)
        .join("expected/calmd.sam");
    let text = fs::read_to_string(&path).unwrap_or_else(|error| panic!("{case}: {error}"));
    let mut histograms = Histograms::default();
    let mut reads = 0;
    for line in text.lines().filter(|line| !line.starts_with('@')) {
        let fields: Vec<&str> = line.split('\t').collect();
        let flags: u16 = fields[1].parse().expect("flags");
        if flags & EXCLUDED != 0 {
            continue;
        }
        let edit_distance: u32 = fields[11..]
            .iter()
            .find_map(|tag| tag.strip_prefix("NM:i:"))
            .unwrap_or_else(|| panic!("{case}: {} has no NM tag", fields[0]))
            .parse()
            .expect("NM");
        // Aligned, inserted and deleted bases.
        let mut columns = 0u64;
        let mut number = 0u64;
        for byte in fields[5].bytes() {
            if byte.is_ascii_digit() {
                number = number * 10 + u64::from(byte - b'0');
            } else {
                if b"MIDX=".contains(&byte) {
                    columns += number;
                }
                number = 0;
            }
        }
        reads += 1;
        *histograms.edit_distances.entry(edit_distance).or_default() += 1;
        // A read without columns has no identity.
        if let Some(tenths) = ((columns - u64::from(edit_distance)) * 1000).checked_div(columns) {
            let percent = format!("{}.{}", tenths / 10, tenths % 10);
            *histograms.identities.entry(percent).or_default() += 1;
        }
    }
    (histograms, reads)
}

/// The rows of `all` in a table of `profile`, value against count.
fn rows(directory: &Path, file: &str) -> BTreeMap<String, u64> {
    let text = fs::read_to_string(directory.join(file)).expect(file);
    text.lines()
        .skip(1)
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            assert_eq!(fields[0], "all", "{file}: {line}");
            (fields[1].to_owned(), fields[2].parse().expect("a count"))
        })
        .collect()
}

/// What `profile -r` counts on `input`, and how many reads it counted.
fn from_profile(case: &str, input: &str, reference: &str) -> (Histograms, u64) {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("identity")
        .join(case);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old output removed");
    }
    let fixtures = repository().join("tests/fixtures");
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .args(["profile", "--no-plots", "--no-report", "-i"])
        .arg(fixtures.join(input))
        .arg("-r")
        .arg(fixtures.join(reference))
        .arg("-o")
        .arg(&directory)
        .output()
        .expect("the command runs");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{case}: {stderr}");
    let histograms = Histograms {
        edit_distances: rows(&directory, "edit_distance.tsv")
            .into_iter()
            .map(|(distance, count)| (distance.parse().expect("an edit distance"), count))
            .collect(),
        identities: rows(&directory, "identity.tsv"),
    };
    let strata = fs::read_to_string(directory.join("strata.tsv")).expect("strata.tsv");
    let all: Vec<&str> = strata.lines().nth(1).expect("a row").split('\t').collect();
    (histograms, all[1].parse().expect("reads"))
}

fn same_as_samtools(case: &str, input: &str, reference: &str) {
    let (expected, selected) = from_samtools(case);
    let (actual, counted) = from_profile(case, input, reference);
    assert_eq!(counted, selected, "{case}: reads counted");
    assert_eq!(actual, expected, "{case}");
}

#[test]
fn substitutions() {
    same_as_samtools("calmd-library", "library.sam", "library.fa");
}

#[test]
fn insertions_and_deletions() {
    same_as_samtools("calmd-indels", "indels.sam", "ref1.fa");
    same_as_samtools(
        "calmd-pmdtools-edges-plain",
        "pmdtools_edges_plain.sam",
        "pmdtools_edges.fa",
    );
}

#[test]
fn clipped_and_skipped_bases() {
    same_as_samtools("calmd-softclip", "softclip.sam", "ref1.fa");
    same_as_samtools("calmd-skipped-regions", "skipped_regions.sam", "ref1.fa");
    same_as_samtools(
        "calmd-pmdtools-edges-deletion-and-clip",
        "pmdtools_edges_deletion_and_clip.sam",
        "pmdtools_edges.fa",
    );
}

#[test]
fn other_letters_in_the_read_and_the_reference() {
    same_as_samtools("calmd-md-shapes", "md_shapes.sam", "masked.fa");
}

/// samtools takes two equal ambiguity codes other than `N` as a match:
/// `R` over the `R` of the reference has `NM` 0 there. `profile` counts
/// every base other than `A`, `C`, `G` and `T` as a mismatch, so that read
/// has edit distance 1 and identity 90.0 %. The three other reads, `Y` and
/// `A` over `R` and `N` over `N`, are mismatches in both.
#[test]
fn equal_ambiguity_codes_are_a_match_in_samtools_only() {
    let case = "calmd-ambiguity-codes";
    let (mut expected, selected) = from_samtools(case);
    let calmd = fs::read_to_string(
        repository()
            .join("tests/golden/samtools")
            .join(case)
            .join("expected/calmd.sam"),
    )
    .expect("calmd.sam");
    let r_over_r = calmd
        .lines()
        .find(|line| line.starts_with("r_over_r\t"))
        .expect("the read r_over_r");
    assert!(r_over_r.contains("\tNM:i:0\t"), "{r_over_r}");
    moved(&mut expected.edit_distances, &0, 1);
    moved(
        &mut expected.identities,
        &"100.0".to_owned(),
        "90.0".to_owned(),
    );
    let (actual, counted) = from_profile(case, "ambiguity_codes.sam", "masked.fa");
    assert_eq!(counted, selected, "{case}: reads counted");
    assert_eq!(actual, expected, "{case}");
}

/// Moves one read in a histogram from one value to another.
fn moved<K: Ord>(histogram: &mut BTreeMap<K, u64>, from: &K, to: K) {
    let count = histogram.get_mut(from).expect("a read to move");
    *count -= 1;
    if *count == 0 {
        histogram.remove(from);
    }
    *histogram.entry(to).or_default() += 1;
}
