//! `cargo xtask regression`: whether a change made the program slower.
//!
//! A CI machine is shared, and the next job gets another one, so times of an
//! earlier job say nothing. This task runs two builds, that of the base and
//! that of the change, by turns on the same machine and input, and compares
//! the least processor time and the least peak memory of each
//! (docs/decisions/0044-regression.md).

use std::fmt::Write as _;
use std::fs;
use std::io::BufWriter;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use anyhow::{Context, Result, bail, ensure};

use crate::golden;
use crate::scale::{Unit, peak_memory};

/// Reads of `tests/fixtures/simulated.sam` are given this many times: 1 million.
const COPIES: u64 = 500;
/// Runs of each program, before a second look.
const ROUNDS: usize = 5;
/// How often a command that seems slower is run again, `ROUNDS` times each.
const LOOKS: usize = 3;
/// By how much of the base a command may take more.
const TIME_MARGIN: f64 = 0.10;
const MEMORY_MARGIN: f64 = 0.10;
/// What the peak memory of the same program varies by, in bytes.
const MEMORY_NOISE: f64 = (2 << 20) as f64;

const COMMANDS: [(&str, &str); 8] = [
    ("legacy", "legacy -i reads.bam -r reference.fa -o OUT"),
    (
        "profile",
        "profile -i reads.bam -o OUT --no-plots --no-report",
    ),
    (
        "profile, 4 threads",
        "profile -i reads.bam -o OUT --no-plots --no-report -@ 4",
    ),
    (
        "profile, tables of mapDamage",
        "profile -i reads.bam -r reference.fa -o OUT --emit mapdamage-2.2.3 --no-plots --no-report",
    ),
    (
        "profile, table of PMDtools",
        "profile -i reads.bam -o OUT --emit pmdtools-0.60 --no-plots --no-report",
    ),
    ("score", "score -i reads.bam --table OUT/scores.tsv"),
    (
        "rescale",
        "rescale -i reads.bam -r reference.fa -o OUT/out.bam --correction fit/correction.tsv",
    ),
    (
        "trim",
        "trim -i reads.bam -o OUT/out.bam --length-5p 2 --length-3p 2",
    ),
];

/// What to do.
pub struct Options {
    /// The program before the change.
    pub base: PathBuf,
    /// The program with it; `None` for the release build of this repository.
    pub head: Option<PathBuf>,
}

/// The least that the runs of one program took.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Least {
    /// Processor seconds.
    seconds: f64,
    /// Peak memory in bytes.
    memory: f64,
}

impl Least {
    const NONE: Self = Self {
        seconds: f64::INFINITY,
        memory: f64::INFINITY,
    };

    fn with(self, other: Self) -> Self {
        Self {
            seconds: self.seconds.min(other.seconds),
            memory: self.memory.min(other.memory),
        }
    }
}

fn slower(base: Least, head: Least) -> bool {
    head.seconds > base.seconds * (1.0 + TIME_MARGIN)
}

fn larger(base: Least, head: Least) -> bool {
    head.memory > base.memory * (1.0 + MEMORY_MARGIN) + MEMORY_NOISE
}

/// Processor time, of the program and the system for it, in the output of
/// `/usr/bin/time -l` (macOS) or `/usr/bin/time -v` (GNU).
fn processor_time(stderr: &str) -> Option<f64> {
    let gnu = |name: &str| -> Option<f64> {
        let line = stderr.lines().find_map(|l| l.trim().strip_prefix(name))?;
        line.trim().parse().ok()
    };
    if let (Some(user), Some(system)) = (gnu("User time (seconds):"), gnu("System time (seconds):"))
    {
        return Some(user + system);
    }
    // "1.23 real  1.10 user  0.05 sys"
    let line = stderr
        .lines()
        .find(|l| l.contains(" real ") && l.contains(" user "))?;
    let words: Vec<&str> = line.split_whitespace().collect();
    let before = |word: &str| -> Option<f64> {
        let at = words.iter().position(|w| *w == word)?;
        words.get(at.checked_sub(1)?)?.parse().ok()
    };
    Some(before("user")? + before("sys")?)
}

/// Runs a command once; `None` if the program refuses it.
fn once(program: &Path, line: &str, work: &Path) -> Result<Option<Least>> {
    let out = work.join("out");
    if out.exists() {
        fs::remove_dir_all(&out)?;
    }
    fs::create_dir_all(&out)?;
    let output = Command::new("/usr/bin/time")
        .arg(if cfg!(target_os = "macos") {
            "-l"
        } else {
            "-v"
        })
        .arg(program)
        .args(line.replace("OUT", "out").split(' '))
        .current_dir(work)
        .stdout(Stdio::null())
        .output()
        .context("starting /usr/bin/time")?;
    if !output.status.success() {
        return Ok(None);
    }
    let said = String::from_utf8_lossy(&output.stderr);
    #[allow(clippy::cast_precision_loss)]
    let memory = peak_memory(&said).context("/usr/bin/time gave no peak memory")? as f64;
    let seconds = processor_time(&said).context("/usr/bin/time gave no processor time")?;
    Ok(Some(Least { seconds, memory }))
}

/// Runs both programs by turns, and again while the change looks worse.
/// `None` if the base does not know the command.
fn both(mut run: impl FnMut(bool) -> Result<Option<Least>>) -> Result<Option<(Least, Least)>> {
    let (mut base, mut head) = (Least::NONE, Least::NONE);
    for _ in 0..LOOKS {
        for round in 0..ROUNDS {
            // Who goes first changes, so that neither always follows the other.
            for is_head in [round % 2 == 1, round % 2 == 0] {
                match (run(is_head)?, is_head) {
                    (Some(found), true) => head = head.with(found),
                    (Some(found), false) => base = base.with(found),
                    (None, true) => bail!("the changed program fails"),
                    (None, false) => return Ok(None),
                }
            }
        }
        if !slower(base, head) && !larger(base, head) {
            break;
        }
    }
    Ok(Some((base, head)))
}

fn row(name: &str, found: Option<(Least, Least)>) -> String {
    let Some((base, head)) = found else {
        return format!("| {name} | not in the base | | | | | |");
    };
    let mib = |bytes: f64| bytes / f64::from(1 << 20);
    let more = |a: f64, b: f64| (b / a - 1.0) * 100.0;
    let verdict = match (slower(base, head), larger(base, head)) {
        (false, false) => "",
        (true, false) => "**slower**",
        (false, true) => "**more memory**",
        (true, true) => "**slower, more memory**",
    };
    format!(
        "| {name} | {:.2} s | {:.2} s | {:+.0} % | {:.1} MiB | {:.1} MiB | {verdict} |",
        base.seconds,
        head.seconds,
        more(base.seconds, head.seconds),
        mib(base.memory),
        mib(head.memory),
    )
}

fn release_build(root: &Path) -> Result<PathBuf> {
    let status = Command::new(env!("CARGO"))
        .current_dir(root)
        .args(["build", "--release", "--package", "damageprofiler-rs"])
        .status()
        .context("building damageprofiler-rs")?;
    ensure!(status.success(), "building damageprofiler-rs failed");
    Ok(root
        .join("target/release")
        .join(format!("damageprofiler-rs{}", std::env::consts::EXE_SUFFIX)))
}

/// One million reads, their reference and a correction for `rescale`.
fn inputs(root: &Path, program: &Path, work: &Path) -> Result<()> {
    let fixtures = root.join("tests/fixtures");
    for (from, to) in [
        ("simulated.sam", "simulated.sam"),
        ("simulated.fa", "reference.fa"),
        ("simulated.fa.fai", "reference.fa.fai"),
    ] {
        fs::copy(fixtures.join(from), work.join(to)).with_context(|| from.to_owned())?;
    }
    for line in [
        // The least score writes every read, as BAM.
        "score -i simulated.sam -o once.bam --no-tag --threshold=-1000",
        "profile -i once.bam -r reference.fa -o once --no-plots --no-report",
        "fit -i once/damageprofiler-rs.json -o fit --mcmc",
    ] {
        let output = Command::new(program)
            .args(line.split(' '))
            .current_dir(work)
            .output()?;
        ensure!(
            output.status.success(),
            "`{line}` failed: {}",
            String::from_utf8_lossy(&output.stderr)
        );
    }
    let unit = Unit::of(&work.join("once.bam"))?;
    let file = fs::File::create(work.join("reads.bam"))?;
    unit.write(BufWriter::new(file), COPIES)?;
    Ok(())
}

pub fn run(options: &Options) -> Result<()> {
    let root = golden::repo_root()?;
    let full =
        |p: &Path| fs::canonicalize(p).with_context(|| format!("the program {}", p.display()));
    let base = full(&options.base)?;
    let head = match &options.head {
        Some(head) => full(head)?,
        None => release_build(&root)?,
    };
    let work = root.join("target/regression");
    if work.exists() {
        fs::remove_dir_all(&work)?;
    }
    fs::create_dir_all(&work)?;
    inputs(&root, &head, &work)?;

    let mut text =
        "| Command | Processor time, base | Changed | | Peak memory, base | Changed | |\n\
        | --- | ---: | ---: | ---: | ---: | ---: | --- |\n"
            .to_owned();
    let mut worse = Vec::new();
    for (name, line) in COMMANDS {
        let found = both(|is_head| once(if is_head { &head } else { &base }, line, &work))
            .with_context(|| format!("`{line}`"))?;
        if found.is_some_and(|(b, h)| slower(b, h) || larger(b, h)) {
            worse.push(name);
        }
        let _ = writeln!(text, "{}", row(name, found));
    }
    print!("{text}");
    ensure!(
        worse.is_empty(),
        "slower than the base by more than {:.0} %, or larger: {}",
        TIME_MARGIN * 100.0,
        worse.join("; ")
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn least(seconds: f64, mib: f64) -> Least {
        Least {
            seconds,
            memory: mib * f64::from(1 << 20),
        }
    }

    #[test]
    fn processor_time_is_read_on_both_systems() {
        let macos = "        1.23 real         1.10 user         0.05 sys\n  4718592  maximum resident set size\n";
        assert!((processor_time(macos).unwrap() - 1.15).abs() < 1e-9);
        let gnu = "\tCommand being timed: \"x\"\n\tUser time (seconds): 1.10\n\tSystem time (seconds): 0.05\n\tPercent of CPU this job got: 99%\n";
        assert!((processor_time(gnu).unwrap() - 1.15).abs() < 1e-9);
        assert_eq!(processor_time("nothing"), None);
    }

    #[test]
    fn a_tenth_more_is_allowed() {
        assert!(!slower(least(1.0, 5.0), least(1.09, 5.0)));
        assert!(slower(least(1.0, 5.0), least(1.11, 5.0)));
        // Small programs may differ by the noise as well.
        assert!(!larger(least(1.0, 5.0), least(1.0, 7.4)));
        assert!(larger(least(1.0, 5.0), least(1.0, 7.6)));
        assert!(larger(least(1.0, 100.0), least(1.0, 113.0)));
    }

    #[test]
    fn the_runs_alternate_and_the_least_counts() {
        let mut order = Vec::new();
        let mut n = 0.0;
        let found = both(|is_head| {
            order.push(is_head);
            n += 1.0;
            Ok(Some(least(10.0 - n / 10.0, 5.0)))
        })
        .unwrap()
        .unwrap();
        assert_eq!(order[..4], [false, true, true, false]);
        assert_eq!(order.len(), 2 * ROUNDS);
        assert_eq!(found, (least(9.1, 5.0), least(9.0, 5.0)));
    }

    #[test]
    fn what_looks_slower_is_looked_at_again() {
        // Slow at first, as on a machine that was busy.
        let mut runs = 0;
        let (base, head) = both(|is_head| {
            runs += 1;
            let busy = is_head && runs <= 2 * ROUNDS;
            Ok(Some(least(if busy { 2.0 } else { 1.0 }, 5.0)))
        })
        .unwrap()
        .unwrap();
        assert_eq!(runs, 4 * ROUNDS);
        assert!(!slower(base, head));
        // Slow every time.
        let mut runs = 0;
        let (base, head) = both(|is_head| {
            runs += 1;
            Ok(Some(least(if is_head { 2.0 } else { 1.0 }, 5.0)))
        })
        .unwrap()
        .unwrap();
        assert_eq!(runs, 2 * ROUNDS * LOOKS);
        assert!(slower(base, head));
        assert!(
            row("x", Some((base, head))).ends_with("+100 % | 5.0 MiB | 5.0 MiB | **slower** |")
        );
    }

    #[test]
    fn a_new_command_is_passed_over_and_a_broken_one_is_not() {
        let new = both(|is_head| Ok(is_head.then_some(least(1.0, 5.0)))).unwrap();
        assert_eq!(new, None);
        assert!(row("x", new).contains("not in the base"));
        assert!(both(|is_head| Ok((!is_head).then_some(least(1.0, 5.0)))).is_err());
    }
}
