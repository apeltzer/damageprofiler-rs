//! `profile --mask-bed`: reference positions counted as `N`.
//!
//! nf-core/eager masks a reference with `bedtools maskfasta` at the
//! positions of a BED file, gives the reads new `MD` tags against it with
//! `samtools calmd` and runs PMDtools on them. The golden cases
//! `bedtools/maskfasta-library`, `samtools/calmd-library-masked` and
//! `pmdtools/library-masked-*` recorded that chain for `library.sam` and
//! `tests/fixtures/mask/library_mask.bed`. A run with the mask has to count
//! what a run on the masked reference counts, apart from the edit distances,
//! which stay those against the reference as it is.

use std::fs;
use std::path::{Path, PathBuf};

use assert_cmd::Command;
use serde_json::Value;

fn repository() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

fn fixture(name: &str) -> String {
    repository()
        .join("tests/fixtures")
        .join(name)
        .to_string_lossy()
        .into_owned()
}

fn golden(case: &str, file: &str) -> String {
    repository()
        .join("tests/golden")
        .join(case)
        .join("expected")
        .join(file)
        .to_string_lossy()
        .into_owned()
}

const MASK: &str = "mask/library_mask.bed";

struct Run {
    directory: PathBuf,
    stderr: String,
    code: Option<i32>,
}

impl Run {
    fn file(&self, name: &str) -> String {
        fs::read_to_string(self.directory.join(name))
            .unwrap_or_else(|error| panic!("{name}: {error}"))
    }

    fn json(&self) -> Value {
        serde_json::from_str(&self.file("damageprofiler-rs.json")).expect("JSON")
    }
}

/// `profile` on `input`, a fixture or a path, with `more`; it may fail.
fn run(test: &str, input: &str, more: &[&str]) -> Run {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("mask")
        .join(test);
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old output removed");
    }
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .args(["profile", "--no-plots", "--no-report", "-i"])
        .arg(fixture(input))
        .arg("-o")
        .arg(&directory)
        .args(more)
        .output()
        .expect("the command runs");
    Run {
        directory,
        stderr: String::from_utf8_lossy(&output.stderr).into_owned(),
        code: output.status.code(),
    }
}

/// `profile` that has to succeed.
fn profile(test: &str, input: &str, more: &[&str]) -> Run {
    let run = run(test, input, more);
    assert_eq!(run.code, Some(0), "{test}: {}", run.stderr);
    run
}

/// The tables that the reference bases make.
const TABLES: [&str; 4] = [
    "counts.tsv",
    "frequencies.tsv",
    "composition.tsv",
    "lengths.tsv",
];

/// The files of mapDamage and PMDtools that `--emit` writes with `-r`.
const COMPAT: [&str; 8] = [
    "compat/mapdamage/results_library/misincorporation.txt",
    "compat/mapdamage/results_library/dnacomp.txt",
    "compat/mapdamage/results_library/5pCtoT_freq.txt",
    "compat/mapdamage/results_library/3pGtoA_freq.txt",
    "compat/mapdamage/results_library/lgdistribution.txt",
    "compat/pmdtools/deamination.txt",
    "compat/pmdtools/platypus.txt",
    "compat/pmdtools/first.txt",
];

/// The tables of the edit distances, which a mask does not change.
const DISTANCES: [&str; 2] = ["edit_distance.tsv", "identity.tsv"];

/// The stretches and positions of the mask, joined as the tool joins them.
fn stretches_and_positions() -> (u64, u64) {
    let text = fs::read_to_string(fixture(MASK)).expect("the mask");
    let mut parts: Vec<(u64, u64)> = text
        .lines()
        .filter(|line| !line.starts_with('#') && !line.starts_with("track"))
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            (
                fields[1].parse().expect("a start"),
                fields[2].parse().expect("an end"),
            )
        })
        .filter(|(start, end)| end > start)
        .collect();
    parts.sort_unstable();
    let mut joined: Vec<(u64, u64)> = Vec::new();
    for (start, end) in parts {
        match joined.last_mut() {
            Some(last) if start <= last.1 => last.1 = last.1.max(end),
            _ => joined.push((start, end)),
        }
    }
    (
        joined.len() as u64,
        joined.iter().map(|(start, end)| end - start).sum(),
    )
}

/// The reads of a recorded `samtools calmd` case with an `N` in their `MD`
/// tag.
fn reads_with_n(case: &str) -> u64 {
    let text = fs::read_to_string(golden(case, "calmd.sam")).expect("the recorded file");
    text.lines()
        .filter(|line| !line.starts_with('@'))
        .filter(|line| {
            line.split('\t')
                .any(|field| field.starts_with("MD:Z:") && field.contains('N'))
        })
        .count() as u64
}

/// Without a reference, the bases come from the `MD` tags; masked, they are
/// those of the tags that `samtools calmd` gives against the masked reference.
#[test]
fn the_mask_counts_what_the_tags_of_a_masked_reference_give() {
    let masked = profile(
        "tags-masked",
        "library.sam",
        &["--mask-bed", &fixture(MASK)],
    );
    let calmd = golden("samtools/calmd-library-masked", "calmd.sam");
    let tagged = profile("tags-calmd", &calmd, &[]);
    let plain = profile("tags-plain", "library.sam", &[]);
    for table in TABLES {
        assert!(masked.file(table) == tagged.file(table), "{table} differs");
    }
    for table in DISTANCES {
        assert!(masked.file(table) == plain.file(table), "{table} differs");
    }
    assert_ne!(masked.file("counts.tsv"), plain.file("counts.tsv"));

    let json = masked.json();
    let (regions, positions) = stretches_and_positions();
    assert_eq!(json["settings"]["mask"]["file"], fixture(MASK));
    assert_eq!(json["settings"]["mask"]["regions"], regions);
    assert_eq!(json["settings"]["mask"]["positions"], positions);
    // A read with a masked base under it has an N in its new MD tag: every
    // read of library.sam under this mask, 684 of them under the other.
    assert_eq!(
        json["reads"]["masked"],
        reads_with_n("samtools/calmd-library-masked")
    );
    let apart = profile(
        "tags-apart",
        "library.sam",
        &["--mask-bed", &fixture("mask/library_mask_apart.bed")],
    );
    let with_n = reads_with_n("samtools/calmd-library-masked-apart");
    assert!(with_n > 100 && with_n < 900, "{with_n}");
    assert_eq!(apart.json()["reads"]["masked"], with_n);
    assert_eq!(plain.json()["settings"]["mask"], Value::Null);
    assert_eq!(plain.json()["reads"]["masked"], 0);
}

/// With a reference, the bases come from the FASTA; masked, they are those
/// of the FASTA that `bedtools maskfasta` writes, the flanks among them,
/// in the tables and in the files of mapDamage and PMDtools.
#[test]
fn with_a_reference_the_mask_counts_what_the_masked_fasta_gives() {
    let reference = fixture("library.fa");
    let mask = fixture(MASK);
    let more = ["--around", "10", "--emit", "mapdamage-2.2.3,pmdtools-0.60"];
    let with =
        |test: &str, options: &[&str]| profile(test, "library.sam", &[options, &more[..]].concat());
    let masked = with("fasta-masked", &["-r", &reference, "--mask-bed", &mask]);
    let fasta = golden("bedtools/maskfasta-library", "masked.fa");
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR")).join("mask/inputs");
    fs::create_dir_all(&directory).expect("a folder");
    // A copy, so that no index is written next to the recorded file.
    let copy = directory.join("masked.fa");
    fs::copy(&fasta, &copy).expect("the FASTA is copied");
    let on_masked = with("fasta-bedtools", &["-r", &copy.to_string_lossy()]);
    let plain = with("fasta-plain", &["-r", &reference]);
    for table in TABLES.iter().chain(&COMPAT) {
        // The tables of mapDamage name the reference file in their header.
        let without_files = |run: &Run| -> String {
            let text = run.file(table);
            text.lines()
                .filter(|line| !line.starts_with("# using mapped file"))
                .map(|line| format!("{line}\n"))
                .collect()
        };
        assert!(
            without_files(&masked) == without_files(&on_masked),
            "{table} differs"
        );
        if table.starts_with("compat") && !table.ends_with("lgdistribution.txt") {
            assert!(
                masked.file(table) != plain.file(table),
                "{table} is the same"
            );
        }
    }
    for table in DISTANCES {
        assert!(masked.file(table) == plain.file(table), "{table} differs");
    }
    // The tags of the reads disagree with the masked FASTA, not with the
    // reference that the mask is applied to.
    assert_eq!(masked.json()["reads"]["md_differs_from_reference"], 0);
    assert_ne!(on_masked.json()["reads"]["md_differs_from_reference"], 0);

    // Without flanks the base after a read is still masked, which the CpG
    // context of its last base and PMDtools' files show.
    let bare = |test: &str, options: &[&str]| {
        let more = [
            "--around",
            "0",
            "--emit",
            "pmdtools-0.60",
            "--treatment",
            "full",
        ];
        profile(test, "library.sam", &[options, &more[..]].concat())
    };
    let masked = bare("bare-masked", &["-r", &reference, "--mask-bed", &mask]);
    let on_masked = bare("bare-bedtools", &["-r", &copy.to_string_lossy()]);
    for table in ["counts.tsv", "compat/pmdtools/deamination.txt"] {
        assert!(
            masked.file(table) == on_masked.file(table),
            "{table} differs"
        );
    }
}

/// The report names the mask and the reads with a masked base under them.
#[test]
fn the_report_names_the_mask_and_the_masked_reads() {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR")).join("mask/report");
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("old output removed");
    }
    let bed = fixture("mask/library_mask_apart.bed");
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .args(["profile", "--no-plots", "-i"])
        .arg(fixture("library.sam"))
        .arg("-o")
        .arg(&directory)
        .args(["--mask-bed", &bed])
        .output()
        .expect("the command runs");
    assert!(output.status.success());
    let page = fs::read_to_string(directory.join("report.html")).expect("the report");
    let json: Value = serde_json::from_str(
        &fs::read_to_string(directory.join("damageprofiler-rs.json")).expect("the summary"),
    )
    .expect("JSON");
    let (regions, positions) = (
        &json["settings"]["mask"]["regions"],
        &json["settings"]["mask"]["positions"],
    );
    for line in [
        "<tr><th scope=\"row\">Of those, reads with a masked reference base under them</th>\
         <td>684</td></tr>"
            .to_owned(),
        format!(
            "<tr><th scope=\"row\">Reference bases taken as N</th><td>{regions} regions of \
             <code>{bed}</code>, {positions} positions</td></tr>"
        ),
    ] {
        assert!(page.contains(&line), "{line}");
    }
}

/// `deamination.txt` of `--emit pmdtools-0.60` for `library.sam`.
fn deamination(test: &str, input: &str, more: &[&str]) -> String {
    let options = [&["--emit", "pmdtools-0.60"][..], more].concat();
    profile(test, input, &options).file("compat/pmdtools/deamination.txt")
}

fn recorded(case: &str) -> String {
    fs::read_to_string(golden(case, "deamination.txt")).expect("recorded")
}

/// The files of PMDtools are those that PMDtools writes from the tags of the
/// masked reference, as nf-core/eager runs it, with and without a
/// reference. With `--CpG` too, where no masked position follows a `C` or
/// comes before a `G`: next to one that does, PMDtools takes the context
/// from the base of the read, which the reference does not have (D-27).
#[test]
fn the_files_of_pmdtools_are_those_of_pmdtools_on_the_masked_reference() {
    let reference = fixture("library.fa");
    for (test, more) in [
        ("pmdtools", &[][..]),
        ("pmdtools-r", &["-r", &reference][..]),
    ] {
        let with = |mask: &str, treatment: &str| {
            let bed = fixture(mask);
            let options = [&["--mask-bed", &bed, "--treatment", treatment][..], more].concat();
            let name = mask.trim_start_matches("mask/").trim_end_matches(".bed");
            deamination(
                &format!("{test}-{name}-{treatment}"),
                "library.sam",
                &options,
            )
        };
        assert!(
            with(MASK, "none") == recorded("pmdtools/library-masked-deamination"),
            "{test}: the masked deamination.txt differs"
        );
        assert!(
            with("mask/library_mask_apart.bed", "full")
                == recorded("pmdtools/library-masked-apart-cpg"),
            "{test}: the masked CpG deamination.txt differs"
        );
        // Next to the other masked positions, the C of CpG are counted as
        // the tags of the masked reference give them, not as PMDtools does.
        let full = with(MASK, "full");
        assert!(full != recorded("pmdtools/library-masked-cpg"), "{test}");
        let calmd = golden("samtools/calmd-library-masked", "calmd.sam");
        let tagged = deamination(&format!("{test}-tags"), &calmd, &["--treatment", "full"]);
        assert!(
            full == tagged,
            "{test}: the CpG table differs from that of the tags"
        );
    }
    // The mask changes the table where PMDtools is matched.
    assert_ne!(
        recorded("pmdtools/library-masked-apart-cpg"),
        recorded("pmdtools/library-deamination-cpg")
    );
}

/// The reads of pairs are masked where their bases lie, and still give the
/// tables of the molecules they were cut from.
#[test]
fn the_reads_of_pairs_are_masked_as_the_molecules() {
    let options = ["--mask-bed", &fixture(MASK)];
    let molecules = profile("pairs-molecules", "library.sam", &options);
    let pairs = profile("pairs-pairs", "library_pairs.sam", &options);
    for table in TABLES {
        assert!(
            molecules.file(table) == pairs.file(table),
            "{table} differs"
        );
    }
    let unmasked = profile("pairs-unmasked", "library_pairs.sam", &[]);
    for table in DISTANCES {
        assert!(pairs.file(table) == unmasked.file(table), "{table} differs");
    }
}

/// A region whose start and end are equal has no position, and masks none;
/// `bedtools maskfasta` masks the positions on both sides of it (D-35).
#[test]
fn a_region_without_a_position_masks_nothing() {
    let between = profile(
        "between",
        "library.sam",
        &["--mask-bed", &fixture("mask/between.bed")],
    );
    let plain = profile("between-plain", "library.sam", &[]);
    for table in TABLES {
        assert!(between.file(table) == plain.file(table), "{table} differs");
    }
    let json = between.json();
    assert_eq!(json["settings"]["mask"]["regions"], 0);
    assert_eq!(json["settings"]["mask"]["positions"], 0);
    assert_eq!(json["reads"]["masked"], 0);

    let sequence = |path: &str| -> Vec<u8> {
        let text = fs::read_to_string(path).expect("a FASTA file");
        text.lines()
            .filter(|line| !line.starts_with('>'))
            .flat_map(|line| line.bytes())
            .collect()
    };
    let reference = sequence(&fixture("library.fa"));
    let masked = sequence(&golden("bedtools/maskfasta-between", "masked.fa"));
    let changed: Vec<usize> = (0..reference.len())
        .filter(|&at| reference[at] != masked[at])
        .collect();
    assert_eq!(changed, [19, 20, 3499, 3500]);
}

/// A BED file that names no sequence of the input is an input error; names
/// that the input lacks among others are named in a warning.
#[test]
fn a_mask_of_other_sequences_is_an_error_and_unknown_names_are_named() {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR")).join("mask/inputs");
    fs::create_dir_all(&directory).expect("a folder");
    let write = |name: &str, text: &str| {
        let path = directory.join(name);
        fs::write(&path, text).expect("the BED file is written");
        path.to_string_lossy().into_owned()
    };
    for (name, text, message) in [
        (
            "other.bed",
            "chr1\t10\t20\n",
            "(--mask-bed): no region is on a reference sequence of the input",
        ),
        (
            "empty.bed",
            "# nothing\n",
            "(--mask-bed): there is no region in it",
        ),
        ("broken.bed", "chrL\tten\t20\n", "(--mask-bed): line 1:"),
    ] {
        let bed = write(name, text);
        let failed = run(name, "library.sam", &["--mask-bed", &bed]);
        assert_eq!(failed.code, Some(2), "{name}: {}", failed.stderr);
        assert!(failed.stderr.contains(message), "{name}: {}", failed.stderr);
    }
    let missing = run("missing", "library.sam", &["--mask-bed", "no/such.bed"]);
    assert_eq!(missing.code, Some(2), "{}", missing.stderr);
    assert!(
        missing
            .stderr
            .contains("cannot read no/such.bed (--mask-bed)")
    );

    let bed = write("some.bed", "chrX\t1\t5\nchrL\t10\t20\nchrY\t1\t2\n");
    let some = profile("some", "library.sam", &["--mask-bed", &bed]);
    assert!(
        some.stderr.contains(
            "warning: 2 names in the mask are not reference sequences of the input and \
             mask nothing: chrX, chrY"
        ),
        "{}",
        some.stderr
    );
    assert_eq!(some.json()["settings"]["mask"]["positions"], 10);
}
