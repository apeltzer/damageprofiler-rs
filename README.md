# damageprofiler-rs

Fast damage pattern profiling for ancient DNA: a Rust rewrite of [DamageProfiler](https://github.com/Integrative-Transcriptomics/DamageProfiler).

> **Status: early development, no release.** Seven commands work. `legacy` takes the command line of DamageProfiler 1.1 and writes its nine text files and `dmgprof.json`, and its plot files drawn by this tool, without log. `profile` counts with this tool's own rules and writes its own tables, plots and an HTML report, which `report` draws again from the summary file, and on request the tables of mapDamage 2.2.3. `fit` estimates the damage model from that file, `score` gives each read its PMD score, `rescale` lowers the qualities of bases that may be damaged, and `trim` masks or clips the ends of reads. `legacy` has been compared with the Java tool on test files and on the few public datasets listed under [Validation status](#validation-status), `profile` only where its rules agree with the Java tool's, and its tables of mapDamage with mapDamage 2.2.3. Use DamageProfiler, mapDamage2 or PMDtools for real work until a release says otherwise. Progress is tracked in [PLAN.md](PLAN.md).

## What it will be

- A drop-in replacement for the Java DamageProfiler 1.1: same command line, same output files, same numbers, so the existing MultiQC module and nf-core module keep working.
- Much faster, with memory use that does not grow with the number of reads. [docs/benchmarks.md](docs/benchmarks.md) has the times next to those of the original tools.
- A superset that also covers what [mapDamage2](https://github.com/ginolhac/mapDamage) and [PMDtools](https://github.com/pontussk/PMDtools) offer: flanking base composition, damage model estimation, base-quality rescaling, PMD scores and filtering, CpG and UDG-aware counting, single-stranded libraries.

The scope, the compatibility rules and the test and benchmark strategy are in [PLAN.md](PLAN.md). What was learned about the original tools is in [docs/research/reference-tools.md](docs/research/reference-tools.md). Decisions with their evidence are in [docs/decisions](docs/decisions).

![Substitution frequencies at both ends of the molecules of a mammoth sample, as profile draws them](docs/images/plots/damage.svg)

## Building

```sh
cargo build --release
./target/release/damageprofiler-rs --help
```

Rust 1.91 or later is required.

## Documentation

[docs/index.md](docs/index.md) is the start page, with [tutorials](docs/tutorials/single-genome.md) on public data. `mkdocs serve` shows it as a site ([CONTRIBUTING.md](CONTRIBUTING.md#documentation)).

## Trying it

As a replacement for DamageProfiler 1.1:

```sh
damageprofiler-rs legacy -i sample.bam -o results/ -t 25
damageprofiler-rs legacy -h
```

The options are those of DamageProfiler 1.1. A copy or link of the binary named `damageprofiler` behaves as `damageprofiler-rs legacy`. Input is SAM, BAM or CRAM (3.0 and 3.1), recognised by content; `-r` takes the FASTA that the reads were mapped to, which CRAM input and reads without an `MD` tag need. The files reproduce the Java tool's known defects on purpose. `--compat fixed` corrects three of them in the same file layout: the edit distance counts, a missing tab, and mean, median and standard deviation of the read lengths.

The plot files have the Java tool's names, `DamagePlot.pdf`, `DamagePlot_five_prime.svg` and so on, and show the numbers of the tables; they are drawn by this tool, in its own style. `-title`, `-yaxis_dp_max`, `-sslib` and the colour options take effect; a colour is a hexadecimal code such as `#8b0000` or a CSS name such as `darkred`. With more than one name in `-s` or `-sf`, `<input>_summary.pdf` beside the folders starts with a table of the reads and the damage at both ends for every name, followed by a page of plots for each.

With this tool's own counting and tables:

```sh
damageprofiler-rs profile -i sample.bam -o results/ --window 25
damageprofiler-rs profile -i sample.bam -o results/ -r reference.fa --around 10
samtools view -u -q 30 sample.bam | damageprofiler-rs profile -i - -o results/
damageprofiler-rs profile -i sample.bam -o results/ --by reference,library --min-reads-per-stratum 100
damageprofiler-rs profile -i sample.bam -o results/ --min-mapq 30 --min-baseq 20 --only-merged
damageprofiler-rs profile -i sample.bam -o results/ --subsample 0.1 --seed 1
damageprofiler-rs profile -i sample.bam -o results/ --references chrM
damageprofiler-rs profile -i sample.bam -o results/ --regions targets.bed
damageprofiler-rs profile -i sample.bam -o results/ --ymax 0.3 --title "Sample 1"
```

Both commands take `--threads N` (`profile` also `-@ N`) to unpack the input and count on several threads. The default is one. The files, the messages and the exit code are the same for any number.

`profile --by` also counts the reads per reference sequence, sample, library or read group, in the same pass; `--min-reads-per-stratum` keeps small groups out of the tables.

`profile --subsample FRACTION` counts a random share of the reads, chosen by read name and `--seed`, so the same reads are chosen in every run and for any number of threads. `profile --max-reads N` stops after the first `N` counted reads and does not read the rest of the input.

`profile --references NAMES` counts only the reads on the named reference sequences, and `profile --regions BED` only the reads that overlap a region of a BED file, chosen as `samtools view -L` chooses them. If the BAM or CRAM file has an index next to it (`.bai`, `.csi`, `.crai`), only the parts of the file that the index names are read; the output is the same with an index and without.

`profile` also draws four plots into `results/plots/`: the substitution frequencies at both ends of the molecule, with `C>T` in red and `G>A` in blue, the read lengths, the edit distances and the identities of the reads, the share of their aligned, inserted and deleted bases that match the reference. `--ymax` fixes the top of the frequency axis, so that the plots of several samples have the same scale; `--plot-positions` sets how many positions are shown, `--title` the title, and `--no-plots` leaves them out.

`results/report.html` shows the main numbers and the same plots in a browser, in a single file that loads nothing. With `--by`, it lists the groups in a table that can be sorted and filtered, and a click on a group shows its numbers and plots. `--no-report` leaves it out.

`report` draws the plots and the report again from the summary file, without the input, for example with the same `--ymax` for several samples:

```sh
damageprofiler-rs report -i results/damageprofiler-rs.json -o results/ --ymax 0.3
```

`fit` estimates the parameters of the damage model of Briggs et al. in mapDamage's formulation from the summary file, with 95% confidence intervals, for all reads and each group ([docs/fit-output.md](docs/fit-output.md)):

```sh
damageprofiler-rs fit -i results/damageprofiler-rs.json -o results/
```

`decay.tsv` has a simpler curve for each group with a test of whether the damage falls off from the ends and q-values, as PyDamage gives for contigs.

With `--mcmc` it also draws from their posterior distribution, as mapDamage does but with a seed; `--emit mapdamage-2.2.3` writes the draws and their plots as mapDamage's files.

`score` gives each read its PMD score, as PMDtools does, and writes the reads with it, those above a threshold, or a table ([docs/score-output.md](docs/score-output.md)):

```sh
damageprofiler-rs score -i sample.bam -o ancient.bam --threshold 3
damageprofiler-rs score -i sample.bam --table scores.tsv --library ss --treatment half
```

`--compat pmdtools-0.60` gives the scores of PMDtools 0.60 with its slips. `profile` can write the same files in its own pass ([docs/profile-output.md](docs/profile-output.md#scores-in-the-same-pass)):

```sh
damageprofiler-rs profile -i sample.bam -o results/ --score-output scored.bam --score-table scores.tsv
```

`rescale` lowers the base qualities of `C>T` and `G>A` by how likely they are damage, as mapDamage does with `--rescale` ([docs/rescale-output.md](docs/rescale-output.md)):

```sh
damageprofiler-rs fit -i results/damageprofiler-rs.json -o results/ --mcmc
damageprofiler-rs rescale -i sample.bam -r reference.fa -o rescaled.bam --correction results/correction.tsv
```

`trim` masks the ends of reads, or soft-clips them, as `trimBam` of bamUtil does ([docs/trim-output.md](docs/trim-output.md)). The lengths are given, those usual for a UDG treatment, or as far as `profile` saw damage above a frequency:

```sh
damageprofiler-rs trim -i sample.bam -o masked.bam --treatment half
damageprofiler-rs trim -i sample.bam -o masked.bam --profile results/damageprofiler-rs.json --max-frequency 0.01
```

MultiQC reads the output of `legacy` with its DamageProfiler module, as it reads the Java tool's. It does not yet read the output of `profile`: a change to MultiQC that does is ready in [contrib/multiqc](contrib/multiqc/damageprofiler-rs.patch) and is to be proposed after the first release ([docs/decisions/0015-multiqc.md](docs/decisions/0015-multiqc.md)).

With `-r`, `profile` also counts the bases of the reference just outside each end of the molecule, 10 unless `--around` says otherwise, and the summary file has the bases of the reference sequences that the reads are on, to compare them with.

`--library ss` and `--treatment half` or `full` say that the library is single-stranded or was treated with UDG. They change no table: they choose the damage that the summary file and the report show first, `C>T` at both ends for a single-stranded library, and after UDG treatment the `C>T` of cytosines in CpG context, at the first base in any context after UDG-half.

The kind of library is never taken from the reads, but it is checked against them: `profile` calls the strandedness and the treatment that the damage shows, by the rules of pmdshodh's mode check, and where they are not those of `--library` and `--treatment` a note on standard error says what the reads show, also for each group of `--by`. The summary file and the report have the calls.

The two reads of a pair that were not merged are counted by `profile` as the two ends of their fragment: the first read gives the 5' end, the last read the 3' end, on the fragment's strand, and the template length of a proper pair is the fragment's length in `lengths.tsv` and for `--min-length` and `--max-length`. `--pairs reads` counts each read as a molecule of its own, as DamageProfiler does.

`--mask-bed sites.bed` takes the reference bases at the positions of a BED file as `N`, such as the sites of a capture panel's SNPs, where a `C>T` can be the allele and not damage. A run with it counts what a run on the reference masked with `bedtools maskfasta`, with `MD` tags given again by `samtools calmd`, counts, the files of mapDamage and PMDtools included, without making either; the edit distances stay those against the reference as it is.

With `--emit mapdamage-2.2.3`, `profile` also writes four tables of mapDamage 2.2.3, `misincorporation.txt` and the three that MultiQC reads, `lgdistribution.txt`, `5pCtoT_freq.txt` and `3pGtoA_freq.txt`, and with `-r` a fifth, `dnacomp.txt`, counted by mapDamage's rules in the same pass, into `results/compat/mapdamage/results_<input>/`. MultiQC reads them as mapDamage's, and so does gargammel: its `mapDamage2prof` and `deamSim -mapdamage` make the same profiles and the same damage of `misincorporation.txt` as of mapDamage's.

`profile` leaves out duplicates and secondary, supplementary and QC-fail reads unless `--exclude-flags` says otherwise, does not count soft-clipped bases, and counts insertions and deletions. `--require-flags`, `--min-mapq`, `--only-merged`, `--min-length` and `--max-length` leave out more reads, and `--min-baseq` leaves out bases of a lower quality, as mapDamage's `--min-basequal` does; how many reads were left out for which reason is in the summary file and the report. The files are described in [docs/profile-output.md](docs/profile-output.md). Every difference from DamageProfiler 1.1, in either command, and from the tables of mapDamage 2.2.3 is listed in [docs/deviations.md](docs/deviations.md).

## Validation status

The [validation report](docs/validation.md) says for each feature what it was compared with, on which data, with what result, and what was not tested. In short:

| Output | Compared with | Result |
| --- | --- | --- |
| `legacy` | DamageProfiler 1.1 | The same bytes in 290 of 290 files on real data |
| `profile --emit` | mapDamage 2.2.3, PMDtools 0.60 | The same tables, but for registered differences |
| `score`, `rescale` and `trim` with `--compat` | PMDtools 0.60, mapDamage 2.2.3, bamUtil 1.0.15 | The same scores, qualities and reads, but for registered differences |
| `fit` | Simulations, mapDamage 2.2.3, metaDMG, PyDamage, ngsBriggs | Every parameter within 0.007 of the truth with 100,000 reads |

[docs/deviations.md](docs/deviations.md) lists every known difference from the original tools. Not tested on real data are single-stranded libraries without UDG treatment.

Speed and memory next to the original tools are in [docs/benchmarks.md](docs/benchmarks.md).

## Credits and citation

This project reimplements methods published by others. If you use it, please cite the original tools as well; the references are in [CREDITS.md](CREDITS.md) and [CITATION.cff](CITATION.cff).

## Use of AI

This project is developed with AI assistance, following the principles at [rewrites.bio](https://rewrites.bio/).

- **Tools and role.** Claude (Anthropic), used through Claude Code, surveyed the original tools, drafted the plan, and writes code, tests and documentation. A human maintainer approves the plan, decides the open points and reviews the work.
- **How correctness is verified.** Expected outputs come only from running the pinned original tools on real data; they are never written or generated by an AI. The comparison rules are in [PLAN.md](PLAN.md), section 6.
- **Where validation is thin.** `legacy` is compared with DamageProfiler 1.1 on the data in the table above and on nothing else: ancient human and mammoth data, a few small modern files, four mappers, SAM, BAM and CRAM 3.0. CRAM 3.1 and CRAM files of other writers than samtools 1.25 are compared with the SAM or BAM file they were written from, by this tool alone. What is missing is listed under the table. `profile` has rules of its own, so only the part of its numbers where the rules agree has an original to be compared with; the rest is tested on inputs built by hand. The tables of mapDamage are compared with mapDamage 2.2.3 on small files only, because mapDamage needs a FASTA file with every sequence of the header and the larger files of the suite name 86. The rows on threads and on more than 2^31 reads compare this tool with itself, and so does the row on groups except for the reference sequence; grouping by read group has not been run on real data with more than three read groups. Speed and memory have not been compared with any original tool. Of the findings about the original tools, most of those for DamageProfiler 1.1 and the counting behaviour of mapDamage2 and PMDtools are confirmed by running them. The kinds of library and the files of PMDtools are compared with PMDtools on double-stranded data only: no single-stranded library is among the real data yet. PMDtools' slips D-27 to D-33 are shown on synthetic reads; on real data the runs that state them differ in the rows and by the amounts the record gives, which is not a proof that nothing else differs there. The record is in [docs/research/reference-tools.md](docs/research/reference-tools.md), section 8.

## Licence

GPL-3.0-or-later, see [LICENSE](LICENSE). DamageProfiler and PMDtools are GPL-3.0; mapDamage2 is MIT.
