# Changelog

All notable changes to this project are recorded here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Unreleased

### Added

- The package is in Bioconda, for Linux and macOS, on Intel or AMD and on ARM or Apple processors.

### Removed

- The Bioconda recipe, the nf-core modules and the patch for nf-core/eager in `contrib`, and `docs/nf-core.md`. The recipe and the modules are kept by [Bioconda](https://github.com/bioconda/bioconda-recipes/tree/master/recipes/damageprofiler-rs) and [nf-core](https://github.com/nf-core/modules/tree/master/modules/nf-core/damageprofilerrs).

## 1.0.0 - 2026-12-29

The first release: a Rust rewrite of DamageProfiler that also covers what mapDamage2 and PMDtools offer. It is a single program for Linux and macOS and needs no Java, R or Python.

### Commands

- `profile` counts substitutions, insertions and deletions by position from both ends, fragment lengths, edit distances, identities and base composition, in one pass. It writes tables, four plots, `report.html` and a summary file in JSON with a schema.
    - Counts per reference sequence, sample, library or read group with `--by`.
    - Filters by flags, mapping quality, base quality, length, regions and reference names, and a random share of the reads that is the same in every run.
    - Knows double- and single-stranded libraries and UDG treatment, and notes when the damage of the reads does not fit what was given.
    - Takes the two reads of an unmerged pair as the ends of one fragment.
    - Writes the tables of mapDamage 2.2.3 and PMDtools 0.60 with `--emit`.
- `legacy` takes the command line of DamageProfiler 1.1 and writes its nine text files and `dmgprof.json`, byte for byte, with its plots in another style. `--compat fixed` corrects three defects of these files. Options for Java, such as `-Xmx4g`, are ignored.
- `fit` estimates the damage model of mapDamage, by maximum likelihood with confidence intervals or from its posterior distribution with a seed, and tests each group of reads for damage.
- `score` gives each read its PMD score, and writes the reads above a threshold or a table.
- `rescale` lowers the qualities of bases that may be damaged.
- `trim` masks or soft-clips the ends of reads, by fixed lengths, by UDG treatment or as far as the damage reaches.
- `report` draws the plots and the report again from the summary file.

### Input

- SAM, BAM, and CRAM 3.0 and 3.1, recognised by content, from files or standard input.
- More threads with `--threads`; the output is the same for any number.
- Files that are cut off or damaged, or do not fit the reference, end with an error or give a warning.

### Compared with the original tools

- `legacy` writes the same bytes as DamageProfiler 1.1 in 290 of 290 files on real data.
- The [validation report](https://github.com/apeltzer/damageprofiler-rs/blob/main/docs/validation.md) has every comparison and the known gaps, the [deviations](https://github.com/apeltzer/damageprofiler-rs/blob/main/docs/deviations.md) every known difference, and the [benchmarks](https://github.com/apeltzer/damageprofiler-rs/blob/main/docs/benchmarks.md) the times.

### Not yet

- MultiQC reads the output of `legacy`, but not that of `profile`.
- The packages for Bioconda and nf-core are prepared and follow this release.
