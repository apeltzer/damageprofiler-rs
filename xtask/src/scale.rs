//! `cargo xtask scale`: more than 2^31 records through the whole program.
//!
//! The Java tool keeps one value per read, and its users met the limit of
//! that (PLAN.md, section 10: "more than 2^31 records (replicated real data,
//! the case in eager #942)"). This task shows what this tool does there:
//!
//! 1. The records of a real BAM file are taken out of it once and packed into
//!    BGZF blocks again.
//! 2. `profile`, `legacy --compat fixed` and `legacy` read a stream made of
//!    the header and these blocks as often as it takes to pass 2^31 records,
//!    and once with a single copy. Nothing of that size is written to disk.
//! 3. For the first two, every count in the output of the many copies has to
//!    be the count of the single copy times the number of copies, and every
//!    frequency the same to the last digit: a frequency is a quotient of two
//!    counts that grew by the same factor, and both stay below 2^53.
//! 4. The default mode of `legacy` writes one table whose columns run
//!    together (D-02), so its files are compared with those of `--compat
//!    fixed` for the same input.
//! 5. Wall-clock time and peak memory of each run are measured; the memory of
//!    the long run must not be far above that of the short one.
//!
//! The Java tool is not run: this is a check of this tool against itself.
//!
//! `--record` writes the result to `tests/scale/record.md`.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::Instant;

use anyhow::{Context, Result, bail, ensure};
use flate2::Compression;
use flate2::write::DeflateEncoder;

use crate::golden;

/// The record this task writes.
const RECORD: &str = "tests/scale/record.md";

/// The file whose records are repeated, as a path of `data/cache/datasets`,
/// and its dataset.
const INPUT: (&str, &str) = ("jk2067", "jk2067/JK2067.bam");

/// One more than the largest number a signed 32-bit integer holds.
const LIMIT: u64 = 1 << 31;

/// The most by which the peak memory of the long run may exceed that of the
/// short run. The counters are of fixed size; what differs is how full the
/// queues between the threads get.
const MEMORY_MARGIN: u64 = 64 << 20;

/// The 28 bytes that end a BGZF file: an empty block.
const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// The most bytes of data in one BGZF block, as htslib writes them.
const BLOCK_DATA: usize = 0xff00;

/// What to do.
pub struct Options {
    /// Copies of the input; `None` for the fewest that pass 2^31 records.
    pub copies: Option<u64>,
    /// Threads of the tool.
    pub threads: usize,
    /// Write `tests/scale/record.md`.
    pub record: bool,
}

/// Packs data into BGZF blocks.
fn bgzf(data: &[u8]) -> Result<Vec<u8>> {
    let mut out = Vec::with_capacity(data.len() / 3);
    let deflate = |chunk: &[u8], level| -> Result<Vec<u8>> {
        let mut encoder = DeflateEncoder::new(Vec::new(), Compression::new(level));
        encoder.write_all(chunk)?;
        Ok(encoder.finish()?)
    };
    for chunk in data.chunks(BLOCK_DATA) {
        let mut deflated = deflate(chunk, 1)?;
        // Data that does not compress can come out longer than it went in, by
        // how much depends on the deflate library that the build has. Stored
        // as it is, it has five bytes more, which fits.
        if 18 + deflated.len() + 8 > 1 << 16 {
            deflated = deflate(chunk, 0)?;
        }
        let size = 18 + deflated.len() + 8;
        ensure!(size <= 1 << 16, "a block of {size} bytes does not fit BGZF");
        let mut crc = flate2::Crc::new();
        crc.update(chunk);
        // gzip header with the extra field `BC`, which holds the block size.
        out.extend_from_slice(&[
            0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0,
        ]);
        out.extend_from_slice(&u16::try_from(size - 1)?.to_le_bytes());
        out.extend_from_slice(&deflated);
        out.extend_from_slice(&crc.sum().to_le_bytes());
        out.extend_from_slice(&u32::try_from(chunk.len())?.to_le_bytes());
    }
    Ok(out)
}

/// A little-endian 32-bit number at `at`, as a length.
fn length_at(bytes: &[u8], at: usize) -> Result<usize> {
    let field: [u8; 4] = bytes
        .get(at..at + 4)
        .context("the BAM file ends inside a length field")?
        .try_into()?;
    Ok(usize::try_from(u32::from_le_bytes(field))?)
}

/// Where the records of unpacked BAM data begin, and how many there are.
fn records_of(bam: &[u8]) -> Result<(usize, u64)> {
    ensure!(bam.starts_with(b"BAM\x01"), "not a BAM file");
    let mut at = 8 + length_at(bam, 4)?;
    let references = length_at(bam, at)?;
    at += 4;
    for _ in 0..references {
        at += 4 + length_at(bam, at)? + 4;
    }
    let start = at;
    let mut records = 0;
    while at < bam.len() {
        at += 4 + length_at(bam, at)?;
        records += 1;
    }
    ensure!(at == bam.len(), "the BAM file ends inside a record");
    Ok((start, records))
}

/// A BAM file taken apart for repeating: its header and its records, each as
/// BGZF blocks of their own.
pub struct Unit {
    header: Vec<u8>,
    records: Vec<u8>,
    /// Number of records.
    count: u64,
}

impl Unit {
    pub fn of(path: &Path) -> Result<Self> {
        let file = fs::File::open(path).with_context(|| format!("opening {}", path.display()))?;
        let mut bam = Vec::new();
        flate2::read::MultiGzDecoder::new(file)
            .read_to_end(&mut bam)
            .with_context(|| format!("unpacking {}", path.display()))?;
        let (start, count) = records_of(&bam)?;
        Ok(Self {
            header: bgzf(&bam[..start])?,
            records: bgzf(&bam[start..])?,
            count,
        })
    }

    /// Writes a BAM file with the records `copies` times.
    pub fn write(&self, mut to: impl Write, copies: u64) -> std::io::Result<()> {
        to.write_all(&self.header)?;
        for _ in 0..copies {
            to.write_all(&self.records)?;
        }
        to.write_all(&BGZF_EOF)?;
        to.flush()
    }
}

/// What a run of the tool took.
struct Measured {
    seconds: f64,
    /// Peak resident memory in bytes, if `/usr/bin/time` could tell.
    peak: Option<u64>,
    stderr: String,
}

/// The peak resident memory in the output of `/usr/bin/time -l` (macOS, bytes)
/// or `/usr/bin/time -v` (GNU, kilobytes).
pub fn peak_memory(stderr: &str) -> Option<u64> {
    stderr.lines().find_map(|line| {
        let line = line.trim();
        if let Some(bytes) = line.strip_suffix("maximum resident set size") {
            bytes.trim().parse().ok()
        } else if let Some(kilobytes) = line.strip_prefix("Maximum resident set size (kbytes):") {
            kilobytes.trim().parse::<u64>().ok().map(|kb| kb * 1024)
        } else {
            None
        }
    })
}

/// Runs a command of the tool on the stream of `copies` copies.
fn measure(
    binary: &Path,
    arguments: &[&str],
    out: &Path,
    threads: usize,
    unit: &Unit,
    copies: u64,
) -> Result<Measured> {
    let time = Path::new("/usr/bin/time");
    let mut command = if time.is_file() {
        let mut command = Command::new(time);
        command.arg(if cfg!(target_os = "macos") {
            "-l"
        } else {
            "-v"
        });
        command.arg(binary);
        command
    } else {
        Command::new(binary)
    };
    command
        .args(arguments)
        .arg("-o")
        .arg(out)
        .args(["--threads", &threads.to_string()])
        .stdin(Stdio::piped())
        .stdout(Stdio::null())
        .stderr(Stdio::piped());
    let started = Instant::now();
    let mut child = command.spawn().context("starting damageprofiler-rs")?;
    let stdin = child.stdin.take().context("no standard input")?;
    let (written, output) = std::thread::scope(|scope| {
        let writer = scope
            .spawn(move || unit.write(std::io::BufWriter::with_capacity(1 << 20, stdin), copies));
        let output = child.wait_with_output();
        (writer.join(), output)
    });
    let seconds = started.elapsed().as_secs_f64();
    let output = output?;
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    ensure!(
        output.status.success(),
        "damageprofiler-rs {} ended with {:?}:\n{stderr}",
        arguments.join(" "),
        output.status.code()
    );
    // A tool that ended well has read everything; the writer cannot have failed.
    written
        .map_err(|_| anyhow::anyhow!("the writing thread panicked"))?
        .context("writing the input")?;
    Ok(Measured {
        seconds,
        peak: peak_memory(&stderr),
        stderr,
    })
}

/// The number before `marker` in a line of the tool's messages.
fn number_before(stderr: &str, marker: &str) -> Option<u64> {
    stderr.lines().find_map(|line| {
        let before = &line[..line.find(marker)?];
        before.split_whitespace().next_back()?.parse().ok()
    })
}

/// Which columns of a table hold counts.
struct Table {
    name: &'static str,
    counts: &'static [&'static str],
    /// The order of the rows depends on the number of reads (D-19).
    any_order: bool,
}

const POSITION_COUNTS: [&str; 26] = [
    "A", "C", "G", "T", "Total", "G>A", "C>T", "A>G", "T>C", "A>C", "A>T", "C>G", "C>A", "T>G",
    "T>A", "G>C", "G>T", "A>-", "T>-", "C>-", "G>-", "->A", "->T", "->C", "->G", "S",
];

const PROFILE_TABLES: [Table; 5] = [
    Table {
        name: "counts.tsv",
        counts: &["count"],
        any_order: false,
    },
    Table {
        name: "lengths.tsv",
        counts: &["count"],
        any_order: false,
    },
    Table {
        name: "edit_distance.tsv",
        counts: &["count"],
        any_order: false,
    },
    Table {
        name: "composition.tsv",
        counts: &["A", "C", "G", "T", "N"],
        any_order: false,
    },
    Table {
        name: "frequencies.tsv",
        counts: &["A", "C", "G", "T"],
        any_order: false,
    },
];

/// `--compat fixed` is used for the legacy run, so that `misincorporation.txt`
/// has its tabs and the columns can be told apart (D-02).
const LEGACY_TABLES: [Table; 9] = [
    Table {
        name: "lgdistribution.txt",
        counts: &["Occurrences"],
        any_order: false,
    },
    Table {
        name: "misincorporation.txt",
        counts: &POSITION_COUNTS,
        any_order: false,
    },
    Table {
        name: "DNA_composition_sample.txt",
        counts: &["A", "C", "G", "T", "Total"],
        any_order: false,
    },
    Table {
        name: "DNA_comp_genome.txt",
        counts: &[],
        any_order: false,
    },
    Table {
        name: "5pCtoT_freq.txt",
        counts: &[],
        any_order: false,
    },
    Table {
        name: "3pGtoA_freq.txt",
        counts: &[],
        any_order: false,
    },
    Table {
        name: "5p_freq_misincorporations.txt",
        counts: &[],
        any_order: false,
    },
    Table {
        name: "3p_freq_misincorporations.txt",
        counts: &[],
        any_order: false,
    },
    Table {
        name: "editDistance.txt",
        counts: &["Occurrences"],
        any_order: true,
    },
];

/// Compares the table of the many copies with that of the single copy. Returns
/// the number of fields compared: counts that are not zero, and others.
fn multiplied(table: &Table, single: &str, many: &str, copies: u64) -> Result<(u64, u64)> {
    let name = table.name;
    let rows = |text: &str| -> Result<(Vec<String>, Vec<String>)> {
        let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
        let names = lines
            .iter()
            .position(|line| !line.starts_with('#'))
            .with_context(|| format!("{name} has no line of column names"))?;
        let mut body = lines.split_off(names + 1);
        if table.any_order {
            body.sort();
        }
        Ok((lines, body))
    };
    let (single_head, single_body) = rows(single)?;
    let (many_head, many_body) = rows(many)?;
    ensure!(
        many_head == single_head,
        "{name}: the lines before the rows differ"
    );
    ensure!(
        many_body.len() == single_body.len(),
        "{name}: {} rows, {} for the single copy",
        many_body.len(),
        single_body.len()
    );
    let columns: Vec<&str> = single_head
        .last()
        .map_or_else(Vec::new, |line| line.split('\t').collect());
    for count in table.counts {
        ensure!(columns.contains(count), "{name} has no column {count}");
    }
    let (mut counts, mut others) = (0, 0);
    for (one_row, all_row) in single_body.iter().zip(&many_body) {
        let one_fields: Vec<&str> = one_row.split('\t').collect();
        let all_fields: Vec<&str> = all_row.split('\t').collect();
        ensure!(all_fields.len() == one_fields.len(), "{name}: {all_row}");
        for (index, (one, all)) in one_fields.iter().zip(&all_fields).enumerate() {
            if columns
                .get(index)
                .is_some_and(|column| table.counts.contains(column))
            {
                // Whole numbers below 2^53: exact as `f64`, also where the
                // legacy files have them with an exponent, as Java prints.
                let one: f64 = one.parse().with_context(|| format!("{name}: {one}"))?;
                let all: f64 = all.parse().with_context(|| format!("{name}: {all}"))?;
                let expected = one * copies as f64;
                ensure!(
                    one.fract() == 0.0 && expected < 9.0e15,
                    "{name}: {one} is no count"
                );
                ensure!(
                    all == expected,
                    "{name}: {all} where {one} times {copies} is expected, in\n{all_row}\nsingle copy:\n{one_row}"
                );
                counts += u64::from(one > 0.0);
            } else {
                ensure!(
                    all == one,
                    "{name}: `{all}` is not `{one}`, in\n{all_row}\nsingle copy:\n{one_row}"
                );
                others += 1;
            }
        }
    }
    Ok((counts, others))
}

/// The folder of `legacy --compat fixed` under `target/scale`.
const FIXED: &str = "legacy-fixed";

/// The JSON file in the folders of a command, and the keys under which every
/// number is a count.
const JSON_FILES: [(&str, &str, &[&str]); 2] = [
    (
        "profile",
        "damageprofiler-rs.json",
        &["reads", "reads_forward", "reads_reverse"],
    ),
    (FIXED, "dmgprof.json", &["lendist_fw", "lendist_rv"]),
];

/// The keys of the standard deviation of the read lengths. It is that of a
/// sample, with one less than the number of reads as divisor, so it is the one
/// number that changes when every read is there several times.
const DEVIATIONS: [&str; 2] = ["std", "std_dev"];

/// How close the standard deviation has to be to the expected one, as a part
/// of it. It is a root of a difference of sums of some 10^13.
const DEVIATION_TOLERANCE: f64 = 1e-9;

/// Compares the JSON file of the many copies with that of the single copy,
/// which counted `reads` reads. Returns the number of values compared: counts
/// that are not zero, and others.
fn json_multiplied(
    name: &str,
    count_keys: &[&str],
    single: &str,
    many: &str,
    copies: u64,
    reads: u64,
) -> Result<(u64, u64)> {
    use serde_json::Value;

    struct Rules<'a> {
        count_keys: &'a [&'a str],
        copies: u64,
        /// What the standard deviation is multiplied by.
        deviation: f64,
        compared: (u64, u64),
    }

    impl Rules<'_> {
        fn compare(
            &mut self,
            path: &str,
            key: &str,
            counts: bool,
            one: &Value,
            all: &Value,
        ) -> Result<()> {
            let counts = counts || self.count_keys.contains(&key);
            match (one, all) {
                (Value::Object(one), Value::Object(all)) => {
                    ensure!(one.keys().eq(all.keys()), "{path}: other keys");
                    for (key, value) in one {
                        self.compare(&format!("{path}/{key}"), key, counts, value, &all[key])?;
                    }
                }
                (Value::Array(one), Value::Array(all)) => {
                    ensure!(
                        one.len() == all.len(),
                        "{path}: {} values, {} for the single copy",
                        all.len(),
                        one.len()
                    );
                    for (index, (one, all)) in one.iter().zip(all).enumerate() {
                        self.compare(&format!("{path}/{index}"), key, counts, one, all)?;
                    }
                }
                (Value::Number(one), Value::Number(all)) if counts => {
                    let (Some(one), Some(all)) = (one.as_u64(), all.as_u64()) else {
                        bail!("{path}: {one} and {all} are no counts");
                    };
                    ensure!(
                        one.checked_mul(self.copies) == Some(all),
                        "{path}: {all} where {one} times {} is expected",
                        self.copies
                    );
                    self.compared.0 += u64::from(one > 0);
                }
                (Value::Number(one), Value::Number(all)) if DEVIATIONS.contains(&key) => {
                    let (Some(one), Some(all)) = (one.as_f64(), all.as_f64()) else {
                        bail!("{path}: {one} and {all} are no numbers");
                    };
                    let expected = one * self.deviation;
                    ensure!(
                        (all - expected).abs() <= expected * DEVIATION_TOLERANCE,
                        "{path}: {all} where {expected} is expected, from {one} for the single copy"
                    );
                    self.compared.1 += 1;
                }
                (one, all) => {
                    ensure!(one == all, "{path}: {all} is not {one}");
                    self.compared.1 += 1;
                }
            }
            Ok(())
        }
    }

    let parse = |text: &str| -> Result<Value> {
        serde_json::from_str(text).with_context(|| format!("reading {name}"))
    };
    // The sum of the squared distances from the mean grows by the number of
    // copies, and the divisor from `reads - 1` to `reads * copies - 1`.
    let (few, all) = (reads as f64, reads as f64 * copies as f64);
    let mut rules = Rules {
        count_keys,
        copies,
        deviation: if reads > 1 {
            (copies as f64 * (few - 1.0) / (all - 1.0)).sqrt()
        } else {
            1.0
        },
        compared: (0, 0),
    };
    rules.compare(name, "", false, &parse(single)?, &parse(many)?)?;
    Ok(rules.compared)
}

/// How far mean and standard deviation of the read lengths in `dmgprof.json`
/// of the default mode of `legacy` may be from the corrected ones, as a part of
/// them. The Java tool counts every length once too often per strand (D-03),
/// which for this many reads changes far less; a greater distance means that a
/// sum went wrong.
const DEFECT_TOLERANCE: f64 = 1e-6;

/// The files of `legacy` that do not depend on `--compat`.
const SAME_IN_BOTH_MODES: [&str; 7] = [
    "lgdistribution.txt",
    "DNA_composition_sample.txt",
    "DNA_comp_genome.txt",
    "5pCtoT_freq.txt",
    "3pGtoA_freq.txt",
    "5p_freq_misincorporations.txt",
    "3p_freq_misincorporations.txt",
];

/// The files of a run by name.
type Files<'a> = dyn Fn(&str) -> Result<String> + 'a;

/// Compares what `legacy` writes in its default mode for the many copies with
/// what `--compat fixed` writes for them, which is compared with the single
/// copy elsewhere. Returns the number of files that are the same byte for
/// byte.
///
/// Three files differ between the modes. `misincorporation.txt` has to be the
/// same apart from tabs (D-02). `editDistance.txt` has a zero for every
/// distance (D-01), so it has to have the rows of the single copy, in any
/// order (D-19). `dmgprof.json` has to hold the same numbers apart from mean
/// and standard deviation of the read lengths (D-03), which have to be close.
fn as_the_fixed_layout(
    java_single: &Files<'_>,
    java_many: &Files<'_>,
    fixed_many: &Files<'_>,
) -> Result<u64> {
    let read = |folder: &Files<'_>, name: &str| folder(name);
    for name in SAME_IN_BOTH_MODES {
        ensure!(
            read(java_many, name)? == read(fixed_many, name)?,
            "{name} is not what --compat fixed writes"
        );
    }

    let name = "misincorporation.txt";
    let without_tabs = |text: String| text.replace('\t', "");
    ensure!(
        without_tabs(read(java_many, name)?) == without_tabs(read(fixed_many, name)?),
        "{name} differs from what --compat fixed writes in more than its tabs"
    );

    let name = "editDistance.txt";
    let sorted = |text: String| {
        let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
        lines.sort();
        lines
    };
    ensure!(
        sorted(read(java_many, name)?) == sorted(read(java_single, name)?),
        "{name} has other rows than for the single copy"
    );

    let name = "dmgprof.json";
    let json = |folder: &Files<'_>| -> Result<serde_json::Value> {
        serde_json::from_str(&read(folder, name)?).with_context(|| format!("reading {name}"))
    };
    let (mut java, mut fixed) = (json(java_many)?, json(fixed_many)?);
    let statistics = |value: &mut serde_json::Value| {
        value
            .as_object_mut()
            .and_then(|object| object.remove("summary_stats"))
            .with_context(|| format!("{name} has no summary_stats"))
    };
    let (java_statistics, fixed_statistics) = (statistics(&mut java)?, statistics(&mut fixed)?);
    ensure!(
        java == fixed,
        "{name} differs from what --compat fixed writes in more than its summary_stats"
    );
    for key in ["mean_readlength", "std", "median"] {
        let number = |value: &serde_json::Value| {
            value[key]
                .as_f64()
                .with_context(|| format!("{name} has no number summary_stats/{key}"))
        };
        let (java, fixed) = (number(&java_statistics)?, number(&fixed_statistics)?);
        let tolerance = if key == "median" {
            0.0
        } else {
            fixed * DEFECT_TOLERANCE
        };
        ensure!(
            (java - fixed).abs() <= tolerance,
            "{name}: summary_stats/{key} is {java}, and {fixed} with --compat fixed"
        );
    }
    Ok(SAME_IN_BOTH_MODES.len() as u64)
}

/// What is checked in the output of a command.
enum Check {
    /// Every table and the JSON file against those of the single copy.
    WithSingleCopy(&'static [Table]),
    /// The files of the default mode of `legacy` against those of `--compat
    /// fixed`.
    WithFixedLayout,
}

/// A command of the tool that is run on a single copy and on many.
struct Leg {
    /// The command as the record names it.
    name: &'static str,
    /// Name of its folders under `target/scale`.
    folder: &'static str,
    arguments: &'static [&'static str],
    /// What follows the number of reads in its messages.
    marker: &'static str,
    check: Check,
}

const LEGS: [Leg; 3] = [
    Leg {
        name: "profile",
        folder: "profile",
        arguments: &["profile", "-i", "-"],
        marker: " records counted",
        check: Check::WithSingleCopy(&PROFILE_TABLES),
    },
    Leg {
        name: "legacy --compat fixed",
        folder: FIXED,
        arguments: &["legacy", "--compat", "fixed", "-i", "/dev/stdin"],
        marker: " reads counted",
        check: Check::WithSingleCopy(&LEGACY_TABLES),
    },
    // After the one above, whose files this one is compared with.
    Leg {
        name: "legacy",
        folder: "legacy",
        arguments: &["legacy", "-i", "/dev/stdin"],
        marker: " reads counted",
        check: Check::WithFixedLayout,
    },
];

/// What was found for one command.
struct Compared {
    leg: &'static Leg,
    single: Measured,
    many: Measured,
    /// Reads the long run counted.
    reads: u64,
    /// What was compared, in words.
    checked: String,
}

fn megabytes(bytes: Option<u64>) -> String {
    bytes.map_or_else(
        || "not measured".to_owned(),
        |bytes| format!("{:.1} MB", bytes as f64 / 1_048_576.0),
    )
}

fn grouped(number: u64) -> String {
    let digits = number.to_string();
    let mut out = String::new();
    for (index, digit) in digits.chars().enumerate() {
        if index > 0 && (digits.len() - index).is_multiple_of(3) {
            out.push(',');
        }
        out.push(digit);
    }
    out
}

/// A line of text that a command prints, or "unknown".
fn output_of(program: &str, arguments: &[&str]) -> String {
    Command::new(program)
        .args(arguments)
        .output()
        .ok()
        .filter(|output| output.status.success())
        .map_or_else(
            || "unknown".to_owned(),
            |output| String::from_utf8_lossy(&output.stdout).trim().to_owned(),
        )
}

fn machine() -> String {
    if cfg!(target_os = "macos") {
        format!(
            "{}, {} cores, {} GB, macOS {}",
            output_of("sysctl", &["-n", "machdep.cpu.brand_string"]),
            output_of("sysctl", &["-n", "hw.ncpu"]),
            output_of("sysctl", &["-n", "hw.memsize"])
                .parse::<u64>()
                .map_or(0, |bytes| bytes >> 30),
            output_of("sw_vers", &["-productVersion"])
        )
    } else {
        format!(
            "{} {}, {} threads",
            std::env::consts::OS,
            std::env::consts::ARCH,
            output_of("nproc", &[])
        )
    }
}

fn record(
    compared: &[Compared],
    unit: &Unit,
    copies: u64,
    threads: usize,
    sha256: &str,
    version: &str,
) -> Result<String> {
    let date = golden::utc_now()?;
    let date = date.split('T').next().unwrap_or(&date);
    let records = unit.count * copies;
    let mut text = String::new();
    writeln!(text, "# More than 2^31 records\n")?;
    writeln!(
        text,
        "Written by `cargo xtask scale --record` on {date}. Do not edit by hand: run the command again.\n"
    )?;
    writeln!(
        text,
        "The {} records of `data/{}` (dataset `{}` of [data/datasets.toml](../../data/datasets.toml), SHA-256 `{sha256}`) were given to the tool {} times over, as one BAM stream on standard input: **{} records**, which is {} more than the largest signed 32-bit integer, 2,147,483,647. The stream is put together while the tool reads it; nothing of that size is on disk.\n",
        grouped(unit.count),
        INPUT.1,
        INPUT.0,
        grouped(copies),
        grouped(records),
        grouped(records.saturating_sub(LIMIT - 1)),
    )?;
    writeln!(
        text,
        "DamageProfiler 1.1 was not run on this input, so nothing here is a comparison with it. It keeps one value per read in memory ([PLAN.md](../../PLAN.md), section 3), and a Java list holds at most 2,147,483,647 of them; that it cannot finish is concluded from that and was not tried.\n"
    )?;
    writeln!(text, "## Result\n")?;
    writeln!(
        text,
        "Every count in the output for the {} copies is the count of a run on a single copy times {}, and every frequency is the same to the last digit. Peak memory did not grow with the input.\n",
        grouped(copies),
        grouped(copies)
    )?;
    writeln!(
        text,
        "| Command | Reads counted | Compared | Time | Peak memory | Peak memory, single copy |\n| --- | ---: | --- | ---: | ---: | ---: |"
    )?;
    for run in compared {
        writeln!(
            text,
            "| `{}` | {} | {} | {:.0} s | {} | {} |",
            run.leg.name,
            grouped(run.reads),
            run.checked,
            run.many.seconds,
            megabytes(run.many.peak),
            megabytes(run.single.peak),
        )?;
    }
    writeln!(
        text,
        "\nA count is a field that holds a count other than zero for the single copy; the other values are positions, names and frequencies, which have to be equal. A count that is zero for the single copy has to be zero and is in neither number. The time includes putting the stream together, and it is one run, not a benchmark. Peak memory is the resident set size that `/usr/bin/time` reports; the run fails if it is more than {} MB above that of the single copy.\n",
        MEMORY_MARGIN >> 20
    )?;
    writeln!(text, "## What was compared with the single copy\n")?;
    writeln!(
        text,
        "| Command | File | Columns with counts |\n| --- | --- | --- |"
    )?;
    for leg in &LEGS {
        let Check::WithSingleCopy(tables) = leg.check else {
            continue;
        };
        for table in tables {
            let counts = if table.counts.is_empty() {
                "none: frequencies only".to_owned()
            } else if table.counts.len() > 6 {
                format!(
                    "the {} from `{}` to `{}`",
                    table.counts.len(),
                    table.counts[0],
                    table.counts[table.counts.len() - 1]
                )
            } else {
                table
                    .counts
                    .iter()
                    .map(|name| format!("`{name}`"))
                    .collect::<Vec<_>>()
                    .join(", ")
            };
            let order = if table.any_order {
                "; rows compared in sorted order"
            } else {
                ""
            };
            writeln!(
                text,
                "| `{}` | `{}` | {counts}{order} |",
                leg.name, table.name
            )?;
        }
        for (_, name, count_keys) in JSON_FILES.iter().filter(|file| file.0 == leg.folder) {
            let keys = count_keys
                .iter()
                .map(|key| format!("`{key}`"))
                .collect::<Vec<_>>()
                .join(", ");
            writeln!(
                text,
                "| `{}` | `{name}` | every number under {keys} |",
                leg.name
            )?;
        }
    }
    writeln!(
        text,
        "\nIn the JSON files the standard deviation of the read lengths is the one number that has to change: it is that of a sample, so with n reads in the single copy it becomes smaller by the factor sqrt({copies} (n - 1) / ({copies} n - 1)). It has to be the expected value to within one part in 10^9. Mean, median, least and greatest length have to be the same.\n"
    )?;
    writeln!(text, "## The default mode of `legacy`\n")?;
    writeln!(
        text,
        "`legacy` without `--compat fixed` writes `misincorporation.txt` as DamageProfiler 1.1 does, without a tab between two of its columns (D-02 in [docs/deviations.md](../../docs/deviations.md)), so the columns of that file cannot be told apart for numbers of this size. Its output for the {} copies was therefore compared with that of `--compat fixed` for the same input:\n",
        grouped(copies)
    )?;
    writeln!(
        text,
        "- {} files have to be the same byte for byte: {}.",
        SAME_IN_BOTH_MODES.len(),
        SAME_IN_BOTH_MODES
            .iter()
            .map(|name| format!("`{name}`"))
            .collect::<Vec<_>>()
            .join(", ")
    )?;
    writeln!(
        text,
        "- `misincorporation.txt` has to be the same apart from tabs."
    )?;
    writeln!(
        text,
        "- `editDistance.txt` holds a zero for every distance (D-01), in an order that depends on the number of reads (D-19): it has to have the rows of the single copy, in any order."
    )?;
    writeln!(
        text,
        "- `dmgprof.json` has to hold the same numbers, apart from mean and standard deviation of the read lengths. DamageProfiler 1.1 counts every length once too often for them (D-03), which this mode reproduces with one addition per read. For this many reads the defect changes them by far less than one part in 10^6, and that is how close they have to be to the corrected ones. The median has to be the same.\n"
    )?;
    writeln!(
        text,
        "The numbers of reads in the messages of all three commands were compared with those for the single copy as well.\n"
    )?;
    writeln!(text, "## Setting\n")?;
    writeln!(
        text,
        "- damageprofiler-rs {version}, built from this repository with `cargo build --release`; `--threads {threads}`"
    )?;
    writeln!(text, "- {}", machine())?;
    for leg in &LEGS {
        writeln!(
            text,
            "- `damageprofiler-rs {} -o <folder> --threads {threads}`",
            leg.arguments.join(" ")
        )?;
    }
    Ok(text)
}

pub fn run(options: &Options) -> Result<()> {
    let root = golden::repo_root()?;
    let input = root.join("data/cache/datasets").join(INPUT.1);
    ensure!(
        input.is_file(),
        "the dataset is not downloaded yet; run `cargo xtask data fetch {}`",
        INPUT.0
    );
    let status = Command::new(env!("CARGO"))
        .current_dir(&root)
        .args(["build", "--release", "--package", "damageprofiler-rs"])
        .status()
        .context("building damageprofiler-rs")?;
    ensure!(status.success(), "building damageprofiler-rs failed");
    let binary = root
        .join("target/release")
        .join(format!("damageprofiler-rs{}", std::env::consts::EXE_SUFFIX));

    let unit = Unit::of(&input)?;
    let copies = options.copies.unwrap_or(LIMIT / unit.count + 1);
    let records = unit.count * copies;
    println!(
        "{} records, {} times: {} records{}",
        grouped(unit.count),
        grouped(copies),
        grouped(records),
        if records >= LIMIT {
            ", more than 2^31 - 1"
        } else {
            " (fewer than 2^31; for a trial only)"
        }
    );
    ensure!(
        !options.record || (records >= LIMIT && options.copies.is_none()),
        "the record is for the run that passes 2^31 records; leave out --copies"
    );

    let work = root.join("target/scale");
    if work.exists() {
        fs::remove_dir_all(&work)?;
    }
    fs::create_dir_all(&work)?;

    let mut compared: Vec<Compared> = Vec::new();
    for leg in &LEGS {
        let name = leg.name;
        let folder = |copies: &str| -> PathBuf { work.join(format!("{}-{copies}", leg.folder)) };
        let run = |copies_name: &str, copies: u64| {
            measure(
                &binary,
                leg.arguments,
                &folder(copies_name),
                options.threads,
                &unit,
                copies,
            )
        };
        let (single, many) = (run("single", 1)?, run("many", copies)?);

        // What the tool says: the reads it counted and the records it read.
        // For `profile` the line is "N of M records counted", for `legacy`
        // "N reads counted".
        let said = |measured: &Measured| -> Result<(u64, u64)> {
            let line = measured
                .stderr
                .lines()
                .find(|line| line.contains(leg.marker))
                .with_context(|| format!("{name} did not say how many reads it counted"))?;
            let numbers = if leg.folder == "profile" {
                number_before(line, " of ").zip(number_before(line, leg.marker))
            } else {
                number_before(line, leg.marker).map(|reads| (reads, reads))
            };
            numbers.with_context(|| format!("no number in `{line}`"))
        };
        let ((counted_single, read_single), (counted_many, read_many)) =
            (said(&single)?, said(&many)?);
        ensure!(
            counted_many == counted_single * copies && read_many == read_single * copies,
            "{name} counted {counted_many} of {read_many} reads, and {counted_single} of {read_single} of the single copy"
        );
        if leg.folder == "profile" {
            ensure!(
                read_many == records,
                "profile read {read_many} of {records} records"
            );
        }

        let checked = match leg.check {
            Check::WithSingleCopy(tables) => {
                let mut fields = (0, 0);
                let mut files = 0;
                let read = |copies: &str, name: &str| fs::read_to_string(folder(copies).join(name));
                for table in tables {
                    let (counts, others) = multiplied(
                        table,
                        &read("single", table.name)?,
                        &read("many", table.name)?,
                        copies,
                    )
                    .with_context(|| format!("{name}, {copies} copies"))?;
                    fields = (fields.0 + counts, fields.1 + others);
                    files += 1;
                }
                for (_, file, count_keys) in JSON_FILES.iter().filter(|file| file.0 == leg.folder) {
                    let (counts, others) = json_multiplied(
                        file,
                        count_keys,
                        &read("single", file)?,
                        &read("many", file)?,
                        copies,
                        counted_single,
                    )
                    .with_context(|| format!("{name}, {copies} copies"))?;
                    fields = (fields.0 + counts, fields.1 + others);
                    files += 1;
                }
                format!(
                    "{} counts and {} other values in {files} files, with the single copy",
                    grouped(fields.0),
                    grouped(fields.1)
                )
            }
            Check::WithFixedLayout => {
                let files = |folder: PathBuf| {
                    move |file: &str| {
                        fs::read_to_string(folder.join(file))
                            .with_context(|| format!("reading {file}"))
                    }
                };
                let same = as_the_fixed_layout(
                    &files(folder("single")),
                    &files(folder("many")),
                    &files(work.join(format!("{FIXED}-many"))),
                )
                .with_context(|| format!("{name}, {copies} copies"))?;
                format!("{same} files the same as with `--compat fixed`, 3 as described below")
            }
        };
        if let (Some(one), Some(all)) = (single.peak, many.peak) {
            ensure!(
                all <= one + MEMORY_MARGIN,
                "{name} took {} for {copies} copies and {} for one: memory grows with the input",
                megabytes(Some(all)),
                megabytes(Some(one))
            );
        }
        println!(
            "{name:<22} {:>6.1} s   peak {}, single copy {}   {checked}",
            many.seconds,
            megabytes(many.peak),
            megabytes(single.peak)
        );
        compared.push(Compared {
            leg,
            single,
            many,
            reads: counted_many,
            checked,
        });
    }

    if options.record {
        let version =
            String::from_utf8_lossy(&Command::new(&binary).arg("--version").output()?.stdout)
                .trim()
                .trim_start_matches("damageprofiler-rs ")
                .to_owned();
        let sums: BTreeMap<String, Option<String>> = crate::data::files()?;
        let Some(Some(sha256)) = sums.get(INPUT.1) else {
            bail!("data/datasets.toml has no checksum for {}", INPUT.1);
        };
        let text = record(&compared, &unit, copies, options.threads, sha256, &version)?;
        let path = root.join(RECORD);
        fs::create_dir_all(path.parent().context("a path with a folder")?)?;
        fs::write(&path, text)?;
        println!("wrote {RECORD}");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A BAM file of the smallest kind: one reference sequence and records of
    /// the given sizes, filled with a byte each.
    fn bam(records: &[usize]) -> Vec<u8> {
        let mut bam = b"BAM\x01".to_vec();
        let text = b"@HD\tVN:1.6\n";
        bam.extend_from_slice(&(text.len() as u32).to_le_bytes());
        bam.extend_from_slice(text);
        bam.extend_from_slice(&1u32.to_le_bytes());
        bam.extend_from_slice(&5u32.to_le_bytes());
        bam.extend_from_slice(b"chr1\0");
        bam.extend_from_slice(&1000u32.to_le_bytes());
        for (index, size) in records.iter().enumerate() {
            bam.extend_from_slice(&(*size as u32).to_le_bytes());
            bam.extend(std::iter::repeat_n(index as u8, *size));
        }
        bam
    }

    #[test]
    fn the_records_of_a_bam_file_are_found_and_counted() {
        let data = bam(&[40, 0, 70_000]);
        let (start, count) = records_of(&data).unwrap();
        assert_eq!(count, 3);
        assert_eq!(start, 4 + 4 + 11 + 4 + 4 + 5 + 4);
        assert_eq!(records_of(&bam(&[])).unwrap().1, 0);
        assert!(records_of(&data[..data.len() - 1]).is_err());
        assert!(records_of(b"@HD\tVN:1.6\n").is_err());
    }

    #[test]
    fn blocks_unpack_to_what_was_packed() {
        // More than one block, and data that does not compress.
        let mut data = bam(&[10, 200_000]);
        let mut state = 1u32;
        for byte in &mut data[100..70_000] {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            *byte = (state >> 24) as u8;
        }
        let packed = bgzf(&data).unwrap();
        assert!(packed.len() < data.len());
        let mut unpacked = Vec::new();
        flate2::read::MultiGzDecoder::new(&packed[..])
            .read_to_end(&mut unpacked)
            .unwrap();
        assert_eq!(unpacked, data);
        // Every block says how long it is.
        let mut at = 0;
        let mut blocks = 0;
        while at < packed.len() {
            assert_eq!(&packed[at..at + 4], &[0x1f, 0x8b, 0x08, 0x04]);
            at += usize::from(u16::from_le_bytes([packed[at + 16], packed[at + 17]])) + 1;
            blocks += 1;
        }
        assert_eq!(at, packed.len());
        assert_eq!(blocks, data.len().div_ceil(BLOCK_DATA));
        assert!(bgzf(&[]).unwrap().is_empty());
    }

    #[test]
    fn a_stream_repeats_the_records_and_not_the_header() {
        let unit = Unit {
            header: b"H".to_vec(),
            records: b"rr".to_vec(),
            count: 2,
        };
        let mut stream = Vec::new();
        unit.write(&mut stream, 3).unwrap();
        assert_eq!(&stream[..7], b"Hrrrrrr");
        assert_eq!(&stream[7..], &BGZF_EOF);
    }

    const TABLE: Table = Table {
        name: "t.tsv",
        counts: &["count", "Total"],
        any_order: false,
    };

    #[test]
    fn counts_have_to_be_multiplied_and_the_rest_equal() {
        let single = "# made by\nname\tcount\tshare\tTotal\na\t3\t0.75\t4.0\nb\t0\t0.0\t0.0\n";
        let many =
            "# made by\nname\tcount\tshare\tTotal\na\t3000000000\t0.75\t4.0E9\nb\t0\t0.0\t0.0\n";
        // Two counts that are not zero; two names and two shares are the rest.
        // The counts that are zero are in neither number.
        assert_eq!(
            multiplied(&TABLE, single, many, 1_000_000_000).unwrap(),
            (2, 4)
        );

        let wrong = |many: &str| {
            multiplied(&TABLE, single, many, 1_000_000_000)
                .unwrap_err()
                .to_string()
        };
        // A count kept in 32 bits: as a signed number, and with the top bits lost.
        for kept in [
            3_000_000_000_u64 as i32 as i64,
            (5_000_000_000_u64 as u32).into(),
        ] {
            let message = wrong(&many.replace("3000000000", &kept.to_string()));
            assert!(
                message.contains("times 1000000000 is expected"),
                "{message}"
            );
        }
        assert!(wrong(&many.replace("4.0E9", "4.0E8")).contains("is expected"));
        assert!(wrong(&many.replace("0.75", "0.7500001")).contains("is not `0.75`"));
        assert!(wrong(&many.replace("# made by", "# made otherwise")).contains("before the rows"));
        assert!(wrong(&many.replace("b\t0\t0.0\t0.0\n", "")).contains("rows"));
        assert!(
            multiplied(
                &Table {
                    counts: &["nothing"],
                    ..TABLE
                },
                single,
                many,
                2
            )
            .is_err()
        );
    }

    #[test]
    fn json_counts_are_multiplied_and_the_deviation_follows_the_number_of_reads() {
        // Lengths 30, 30, 40, 50: mean 37.5, and a sum of squares of 275.
        let json = |reads: u64, deviation: f64| {
            format!(
                r#"{{"input":"-","reads":{{"records":{},"used":{reads},"skipped":{{"unplaced":0}}}},
                "strata":[{{"reads_forward":{reads},"length":{{"mean":37.5,"std_dev":{deviation},"min":30,"max":50}},
                "damage":[0.25,0.5]}}]}}"#,
                reads + reads / 4
            )
        };
        let deviation = |reads: f64, copies: f64| (275.0 * copies / (reads * copies - 1.0)).sqrt();
        let single = json(4, deviation(4.0, 1.0));
        let check = |many: &str| {
            json_multiplied(
                "j.json",
                &["reads", "reads_forward"],
                &single,
                many,
                1000,
                4,
            )
        };
        let many = json(4000, deviation(4.0, 1000.0));
        // Three counts that are not zero; a name, five numbers and the deviation.
        // The count that is zero is in neither number.
        assert_eq!(check(&many).unwrap(), (3, 7));

        let wrong = |many: &str| format!("{:#}", check(many).unwrap_err());
        // The deviation of the single copy, and one that is off by a millionth.
        assert!(wrong(&json(4000, deviation(4.0, 1.0))).contains("strata/0/length/std_dev"));
        assert!(wrong(&json(4000, deviation(4.0, 1000.0) * 1.000_001)).contains("is expected"));
        assert!(
            wrong(&many.replace("\"used\":4000", "\"used\":4001"))
                .contains("reads/used: 4001 where 4 times 1000")
        );
        assert!(
            wrong(&many.replace("\"reads_forward\":4000", "\"reads_forward\":-294967296"))
                .contains("no counts")
        );
        assert!(wrong(&many.replace("37.5", "37.6")).contains("length/mean: 37.6 is not 37.5"));
        assert!(wrong(&many.replace("\"max\":50", "\"max\":50000")).contains("length/max"));
        assert!(
            wrong(&many.replace("0.5]", "0.5,0.5]")).contains("3 values, 2 for the single copy")
        );
        assert!(wrong(&many.replace("\"input\"", "\"output\"")).contains("other keys"));
        assert!(wrong("{").contains("reading j.json"));
    }

    #[test]
    fn the_default_mode_of_legacy_is_held_against_the_fixed_layout() {
        use std::collections::HashMap;

        fn folder<'a>(files: &'a HashMap<&'a str, String>) -> impl Fn(&str) -> Result<String> + 'a {
            |name| {
                files
                    .get(name)
                    .cloned()
                    .with_context(|| format!("no file {name}"))
            }
        }
        let json = |mean: f64, deviation: f64, median: f64, count: u64| {
            format!(
                r#"{{"lendist_fw":{{"30":{count}}},"dmg_5p":[0.5],"summary_stats":{{"std":{deviation},"median":{median},"mean_readlength":{mean}}}}}"#
            )
        };
        let mut fixed: HashMap<&str, String> = SAME_IN_BOTH_MODES
            .iter()
            .map(|name| (*name, format!("{name}\n1\t2\n")))
            .collect();
        fixed.insert("misincorporation.txt", "a\tb\tc\n1\t2.0E9\t3\n".to_owned());
        fixed.insert(
            "editDistance.txt",
            "d\tn\n0.0\t7000\n1.0\t3000\n".to_owned(),
        );
        fixed.insert("dmgprof.json", json(48.5, 14.5, 44.0, 9000));
        let mut java_many = fixed.clone();
        java_many.insert("misincorporation.txt", "a\tb\tc\n1\t2.0E93\n".to_owned());
        java_many.insert("editDistance.txt", "d\tn\n1.0\t0.0\n0.0\t0.0\n".to_owned());
        java_many.insert("dmgprof.json", json(48.500_000_1, 14.499_999_9, 44.0, 9000));
        let mut java_single = HashMap::new();
        java_single.insert("editDistance.txt", "d\tn\n0.0\t0.0\n1.0\t0.0\n".to_owned());

        let check = |java_many: &HashMap<&str, String>| {
            as_the_fixed_layout(&folder(&java_single), &folder(java_many), &folder(&fixed))
        };
        assert_eq!(check(&java_many).unwrap(), 7);

        let with = |name: &'static str, content: String| {
            let mut changed = java_many.clone();
            changed.insert(name, content);
            format!("{:#}", check(&changed).unwrap_err())
        };
        assert!(
            with("5pCtoT_freq.txt", "other".to_owned()).contains("5pCtoT_freq.txt is not what")
        );
        assert!(
            with("misincorporation.txt", "a\tb\tc\n1\t2.0E94\n".to_owned())
                .contains("more than its tabs")
        );
        assert!(with("editDistance.txt", "d\tn\n1.0\t0.0\n".to_owned()).contains("other rows"));
        assert!(
            with("editDistance.txt", "d\tn\n1.0\t0.0\n0.0\t7000\n".to_owned())
                .contains("other rows")
        );
        assert!(
            with("dmgprof.json", json(48.5, 14.5, 44.0, 9001))
                .contains("more than its summary_stats")
        );
        assert!(
            with("dmgprof.json", json(48.6, 14.5, 44.0, 9000))
                .contains("summary_stats/mean_readlength is 48.6")
        );
        assert!(with("dmgprof.json", json(48.5, 14.4, 44.0, 9000)).contains("summary_stats/std"));
        assert!(
            with("dmgprof.json", json(48.5, 14.5, 44.5, 9000)).contains("summary_stats/median")
        );
        assert!(with("dmgprof.json", "{}".to_owned()).contains("no summary_stats"));
    }

    #[test]
    fn rows_in_another_order_are_matched_if_the_table_says_so() {
        let single = "distance\tcount\n0.0\t0\n1.0\t0\n2.0\t0\n";
        let many = "distance\tcount\n2.0\t0\n0.0\t0\n1.0\t0\n";
        let table = |any_order| Table {
            name: "e.txt",
            counts: &["count"],
            any_order,
        };
        assert!(multiplied(&table(true), single, many, 5).is_ok());
        assert!(multiplied(&table(false), single, many, 5).is_err());
    }

    #[test]
    fn peak_memory_is_read_from_both_kinds_of_time() {
        let macos = "        1.23 real         1.10 user         0.05 sys\n             4718592  maximum resident set size\n";
        assert_eq!(peak_memory(macos), Some(4_718_592));
        let gnu = "\tElapsed (wall clock) time (h:mm:ss or m:ss): 0:01.23\n\tMaximum resident set size (kbytes): 4608\n";
        assert_eq!(peak_memory(gnu), Some(4_718_592));
        assert_eq!(peak_memory("125285 reads counted"), None);
    }

    #[test]
    fn the_number_of_reads_is_read_from_the_messages() {
        assert_eq!(
            number_before(
                "125285 reads counted, files written to out",
                " reads counted"
            ),
            Some(125_285)
        );
        assert_eq!(number_before("nothing here", " reads counted"), None);
        assert_eq!(grouped(2_154_902_000), "2,154,902,000");
    }
}
