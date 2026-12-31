# damageprofiler-rs

Damage patterns of ancient DNA from SAM, BAM and CRAM files: a Rust rewrite of [DamageProfiler](https://github.com/Integrative-Transcriptomics/DamageProfiler) that also covers what [mapDamage2](https://github.com/ginolhac/mapDamage) and [PMDtools](https://github.com/pontussk/PMDtools) offer.

- **A replacement for DamageProfiler 1.1.** `legacy` takes the same command line and writes the same text files and `dmgprof.json`, byte for byte, so MultiQC reads them as before.
- **Fast, in little memory.** On 1 million reads of a human genome it is 14 times faster than DamageProfiler and 11 times faster than mapDamage. Without a reference, memory does not grow with the number of reads. [Benchmarks](docs/benchmarks.md) has all times and what was compared.
- **One program** without Java, R or Python.

![Substitution frequencies at both ends of the molecules of a mammoth sample, as profile draws them](docs/images/plots/damage.svg)

## Install

For Linux and macOS, from [Bioconda](https://anaconda.org/bioconda/damageprofiler-rs):

```sh
conda install -c conda-forge -c bioconda damageprofiler-rs
```

Or download the program from the [releases](https://github.com/apeltzer/damageprofiler-rs/releases). [Installing](docs/installing.md) has the details, containers, and how to build it with Cargo.

## Use

```sh
damageprofiler-rs profile -i sample.bam -o results/
```

This writes tables, plots and `report.html` into `results/`. CRAM files, and reads without an `MD` tag, need the reference too: `-r reference.fa`.

| Command | What it does | Instead of |
| --- | --- | --- |
| [`profile`](docs/commands/profile.md) | Counts substitutions, fragment lengths, edit distances and base composition, for all reads or per reference, sample, library or read group | DamageProfiler, mapDamage2, `pmdtools --deamination` |
| [`legacy`](docs/commands/legacy.md) | Takes the command line of DamageProfiler 1.1 and writes its files | DamageProfiler |
| [`report`](docs/commands/report.md) | Draws the plots and the report again | |
| [`fit`](docs/commands/fit.md) | Estimates the damage model, and tests each reference for damage | mapDamage2, PyDamage |
| [`score`](docs/commands/score.md) | Gives each read its PMD score, and keeps those above a threshold | PMDtools |
| [`rescale`](docs/commands/rescale.md) | Lowers the qualities of bases that may be damaged | `mapDamage --rescale` |
| [`trim`](docs/commands/trim.md) | Masks or clips the ends of reads | `bam trimBam` |

**In place of DamageProfiler**, put `damageprofiler-rs legacy` where `damageprofiler` was:

```sh
damageprofiler-rs legacy -i sample.bam -r reference.fa -o results/ -t 25
```

It reproduces the known defects of the Java tool on purpose; `--compat fixed` corrects three of them. The plots show the same numbers in another style.

**`profile` counts by rules of its own**, so its numbers can differ from those of the original tools: it leaves out duplicates, for example, and takes the two reads of a pair as the ends of one fragment. [Deviations](docs/deviations.md) lists every known difference.

## Documentation

- [Start page](docs/index.md), with tutorials on [a single genome](docs/tutorials/single-genome.md), [many references](docs/tutorials/many-references.md), [UDG and single-stranded libraries](docs/tutorials/library-types.md), [rescaling](docs/tutorials/rescaling.md) and [finding ancient reads](docs/tutorials/pmd-filtering.md)
- Changing over from [DamageProfiler](docs/migration/damageprofiler.md), [mapDamage2](docs/migration/mapdamage.md) or [PMDtools](docs/migration/pmdtools.md)
- [All files that are written](docs/files.md)
- Modules for Nextflow pipelines are in [nf-core/modules](https://github.com/nf-core/modules/tree/master/modules/nf-core/damageprofilerrs)
- [How to contribute](CONTRIBUTING.md), the [plan](PLAN.md) and the [decisions with their evidence](docs/decisions)

## Validation status

The [validation report](docs/validation.md) says for each feature what it was compared with, on which data, with what result, and what was not tested. In short:

| Output | Compared with | Result |
| --- | --- | --- |
| `legacy` | DamageProfiler 1.1 | The same bytes in 290 of 290 files on real data |
| `profile --emit` | mapDamage 2.2.3, PMDtools 0.60 | The same tables, but for registered differences |
| `score`, `rescale` and `trim` with `--compat` | PMDtools 0.60, mapDamage 2.2.3, bamUtil 1.0.15 | The same scores, qualities and reads, but for registered differences |
| `fit` | Simulations, mapDamage 2.2.3, metaDMG, PyDamage, ngsBriggs | Every parameter within 0.007 of the truth with 100,000 reads |

**Known gaps:** single-stranded libraries without UDG treatment were tested on simulated reads only. MultiQC does not read the output of `profile` yet; a [change to MultiQC](https://github.com/MultiQC/MultiQC/pull/3893) is proposed. Windows was not tried.

## Credits and citation

This project reimplements methods published by others. If you use it, please cite the original tools as well; the references are in [CREDITS.md](CREDITS.md) and [CITATION.cff](CITATION.cff).

## Use of AI

This project is developed with AI assistance, following the principles at [rewrites.bio](https://rewrites.bio/).

- **Tools and role.** Claude (Anthropic), used through Claude Code, surveyed the original tools, drafted the plan, and writes code, tests and documentation. A human maintainer approves the plan, decides the open points and reviews the work.
- **How correctness is verified.** Expected outputs come only from running the pinned original tools; they are never written or generated by an AI. The comparison rules are in [PLAN.md](PLAN.md), section 6.
- **Where validation is thin.** What has no original to compare with is tested on simulated reads and on inputs built by hand: the rules of `profile` where they differ from those of the original tools, unmerged pairs, and more than one thread. The [known gaps](docs/validation.md#known-gaps) are listed in the validation report.

## Licence

GPL-3.0-or-later, see [LICENSE](LICENSE). DamageProfiler and PMDtools are GPL-3.0; mapDamage2 is MIT.
