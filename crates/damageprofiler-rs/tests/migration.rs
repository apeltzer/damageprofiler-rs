//! The migration guides, `docs/migration`, name every option of the original
//! tools and no option of this one that does not exist, and their commands run.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};

use assert_cmd::Command;

/// The options of `damageprofiler -h`, version 1.1.
const DAMAGEPROFILER: &str = "-h --help -v --version -i -o -r -t -s -sf -l -title -yaxis_dp_max \
    -color_c_t -color_g_a -color_insertions -color_deletions -color_other -only_merged -sslib";

/// Those of version 0.4.9 that 1.1 does not have.
const DAMAGEPROFILER_049: &str = "--input --output --reference --length --threshold --title \
    --specie --specieslist -yaxis_damageplot -merged --all_mapped_and_merged_reads -useall \
    --use_all_reads -xaxis_histo_id_min -xaxis_histo_id_max -xaxis_histo_length_min \
    -xaxis_histo_length_max -version";

/// The options of `mapDamage --help`, version 2.2.3, and `--no-plot`, which it
/// takes but does not show.
const MAPDAMAGE: &str = "--version -h --help -i --input -r --reference -n --downsample \
    --downsample-seed --merge-reference-sequences -l --length -a --around -Q --min-basequal -d \
    --folder -f --fasta --plot-only -q --quiet -v --verbose --no-plot -y --ymax -m --readplot -b \
    --refplot -t --title --rand --burn --adjust --iter --forward --reverse --var-disp \
    --jukes-cantor --diff-hangs --fix-nicks --use-raw-nick-freq --single-stranded --theme-bw \
    --seq-length --stats-only --no-stats --check-R-packages --rescale --rescale-only \
    --rescale-out --rescale-length-5p --rescale-length-3p";

/// The options of `pmdtools --help`, version 0.60.
const PMDTOOLS: &str = "--version -h --help --adjustss -n --number -c --chromosome -m \
    --requiremapq --readlength --maxlength --minlength --maxGC --minGC -q --requirebaseq -d \
    --deamination --CpG --UDGplus --ss --PMDSprim --PMDSprimthreshold --UDGhalf --UDGminus \
    --EcoliCpG --Ecoli --maskss --Leipzigsimple --customterminus --flagss --noCpG --first --range \
    --polymorphism_ancient --polymorphism_contamination --PMDpparam --PMDconstant --noclips \
    --noindels --onlyclips --onlydeletions --onlyinsertions --nodeletions --noinsertions \
    --notreverse -p --printDS --verbose --printalignments --maskterminaldeaminations \
    --maskterminalbases -t --threshold --upperthreshold --perc_identity -a --adjustbaseq \
    --adjustbaseq_all --dry --samtoolspath --basecomposition -r --refseq --header --estimate \
    --estimatebase --platypus --writesamfield -b --basic --terminal --stats";

/// The tables of options: the page, the head of their first column, and the
/// options that have to be in it.
const TABLES: [(&str, &str, &str); 4] = [
    ("damageprofiler.md", "DamageProfiler 1.1", DAMAGEPROFILER),
    (
        "damageprofiler.md",
        "DamageProfiler 0.4.9",
        DAMAGEPROFILER_049,
    ),
    ("mapdamage.md", "mapDamage 2.2.3", MAPDAMAGE),
    ("pmdtools.md", "PMDtools 0.60", PMDTOOLS),
];

fn repository() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

fn page(name: &str) -> String {
    fs::read_to_string(repository().join("docs/migration").join(name)).expect("a page")
}

fn program() -> Command {
    Command::cargo_bin("damageprofiler-rs").expect("binary built")
}

/// The texts between single backticks.
fn spans(text: &str) -> impl Iterator<Item = &str> {
    text.split('`').skip(1).step_by(2)
}

/// The cells of the rows of all tables whose first two heads are `tool` and `Here`.
fn rows(page: &str, tool: &str) -> Vec<Vec<String>> {
    let mut found = Vec::new();
    let mut inside = false;
    for line in page.lines() {
        if !line.starts_with('|') {
            inside = false;
            continue;
        }
        let cells: Vec<String> = line
            .trim_matches('|')
            .split(" | ")
            .map(|cell| cell.trim().to_owned())
            .collect();
        if inside {
            found.push(cells);
        } else {
            inside = cells[0] == tool && cells[1] == "Here";
        }
    }
    found
}

/// The options in the help of each command, and of the program under its own name.
struct Options(BTreeMap<String, BTreeSet<String>>);

impl Options {
    fn read() -> Self {
        let commands = [
            "damageprofiler-rs",
            "profile",
            "legacy",
            "report",
            "fit",
            "score",
            "rescale",
            "trim",
        ];
        Self(
            commands
                .iter()
                .map(|&command| {
                    let mut run = program();
                    if command != "damageprofiler-rs" {
                        run.arg(command);
                    }
                    let output = run.arg("--help").output().expect("the help");
                    let help = String::from_utf8(output.stdout).expect("text");
                    let options = help
                        .split(|c: char| !(c.is_ascii_alphanumeric() || "-_@".contains(c)))
                        .filter(|word| word.starts_with('-') && word.len() > 1)
                        .map(str::to_owned)
                        .collect();
                    (command.to_owned(), options)
                })
                .collect(),
        )
    }

    /// Fails if a command line that begins with a command has an option that
    /// the command does not have.
    fn check(&self, line: &str) {
        let mut words = line.split_whitespace();
        let command = words.next().expect("a command");
        let options = self
            .0
            .get(command)
            .unwrap_or_else(|| panic!("no command {command} in: {line}"));
        for word in words.filter(|word| word.starts_with('-') && *word != "-") {
            assert!(options.contains(word), "{command} has no {word}: {line}");
        }
    }
}

/// The commands in the blocks marked as `sh`, a line each.
fn commands(page: &str) -> Vec<String> {
    page.split("```sh\n")
        .skip(1)
        .flat_map(|rest| {
            let block = rest.split("```").next().expect("a block");
            block.lines().map(str::to_owned).collect::<Vec<_>>()
        })
        .collect()
}

#[test]
fn every_option_of_the_originals_is_in_the_guides() {
    for (name, tool, options) in TABLES {
        let page = page(name);
        let listed: Vec<String> = rows(&page, tool)
            .iter()
            .flat_map(|cells| spans(&cells[0]).map(str::to_owned).collect::<Vec<_>>())
            .filter(|span| span.starts_with('-'))
            .map(|span| span.split(' ').next().expect("a word").to_owned())
            .collect();
        let unique: BTreeSet<&str> = listed.iter().map(String::as_str).collect();
        assert_eq!(unique.len(), listed.len(), "{tool}: an option twice");
        assert_eq!(unique, options.split_whitespace().collect(), "{tool}");
    }
}

#[test]
fn the_guides_name_only_options_that_exist() {
    let options = Options::read();
    for (name, tool, _) in TABLES {
        let mut checked = 0;
        for cells in rows(&page(name), tool) {
            if !cells[0].starts_with("`-") || cells[1] == "none" {
                continue;
            }
            let mut any = false;
            for span in spans(&cells[1]) {
                options.check(span);
                any = true;
            }
            assert!(any, "{tool}: no command for {}", cells[0]);
            checked += 1;
        }
        assert!(checked >= 5, "{tool}: only {checked} rows");
    }
}

#[test]
fn the_commands_of_the_guides_run() {
    let options = Options::read();
    for name in ["damageprofiler.md", "mapdamage.md", "pmdtools.md"] {
        let directory = Path::new(env!("CARGO_TARGET_TMPDIR"))
            .join("migration")
            .join(name);
        if directory.exists() {
            fs::remove_dir_all(&directory).expect("old output removed");
        }
        fs::create_dir_all(&directory).expect("directory made");
        // The input is told by its content, so SAM may be called sample.bam.
        for (from, to) in [
            ("simulated.sam", "sample.bam"),
            ("simulated.fa", "reference.fa"),
        ] {
            fs::copy(
                repository().join("tests/fixtures").join(from),
                directory.join(to),
            )
            .expect("a copy");
        }
        let mut ran = 0;
        for line in commands(&page(name)) {
            let (before, command) = line
                .split_once("damageprofiler-rs ")
                .unwrap_or_else(|| panic!("another command: {line}"));
            options.check(command);
            // Behind a pipe from samtools, which may not be there.
            if !before.is_empty() {
                continue;
            }
            let mut run = program();
            run.current_dir(&directory).args(command.split_whitespace());
            if command.contains("--mcmc") {
                run.args(["--burn", "100", "--iter", "200"]);
            }
            let output = run.output().expect("the command runs");
            assert!(output.status.success(), "{line}: {output:?}");
            ran += 1;
        }
        assert!(ran > 1, "{name}: only {ran} commands");
    }
}
