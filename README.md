# damageprofiler-rs

Fast damage pattern profiling for ancient DNA: a Rust rewrite of [DamageProfiler](https://github.com/Integrative-Transcriptomics/DamageProfiler).

> **Status: early development, no release.** Three commands work. `legacy` takes the command line of DamageProfiler 1.1 and writes its nine text files and `dmgprof.json`, and its plot files drawn by this tool, without log. `profile` counts with this tool's own rules and writes its own tables, plots and an HTML report, which `report` draws again from the summary file, and on request the tables of mapDamage 2.2.3. `legacy` has been compared with the Java tool on test files and on the few public datasets listed under [Validation status](#validation-status), `profile` only where its rules agree with the Java tool's, and its tables of mapDamage with mapDamage 2.2.3. Use DamageProfiler, mapDamage2 or PMDtools for real work until a release says otherwise. Progress is tracked in [PLAN.md](PLAN.md).

## What it will be

- A drop-in replacement for the Java DamageProfiler 1.1: same command line, same output files, same numbers, so the existing MultiQC module and nf-core module keep working.
- Much faster, with memory use that does not grow with the number of reads or the size of the reference.
- A superset that also covers what [mapDamage2](https://github.com/ginolhac/mapDamage) and [PMDtools](https://github.com/pontussk/PMDtools) offer: flanking base composition, damage model estimation, base-quality rescaling, PMD scores and filtering, CpG and UDG-aware counting, single-stranded libraries.

The scope, the compatibility rules and the test and benchmark strategy are in [PLAN.md](PLAN.md). What was learned about the original tools is in [docs/research/reference-tools.md](docs/research/reference-tools.md). Decisions with their evidence are in [docs/decisions](docs/decisions).

## Building

```sh
cargo build --release
./target/release/damageprofiler-rs --help
```

Rust 1.91 or later is required.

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

`profile` also draws three plots into `results/plots/`: the substitution frequencies at both ends of the molecule, with `C>T` in red and `G>A` in blue, the read lengths and the edit distances. `--ymax` fixes the top of the frequency axis, so that the plots of several samples have the same scale; `--plot-positions` sets how many positions are shown, `--title` the title, and `--no-plots` leaves them out.

`results/report.html` shows the main numbers and the same plots in a browser, in a single file that loads nothing. With `--by`, it lists the groups in a table that can be sorted and filtered, and a click on a group shows its numbers and plots. `--no-report` leaves it out.

`report` draws the plots and the report again from the summary file, without the input, for example with the same `--ymax` for several samples:

```sh
damageprofiler-rs report -i results/damageprofiler-rs.json -o results/ --ymax 0.3
```

MultiQC reads the output of `legacy` with its DamageProfiler module, as it reads the Java tool's. It does not yet read the output of `profile`: a change to MultiQC that does is ready in [contrib/multiqc](contrib/multiqc/damageprofiler-rs.patch) and is to be proposed after the first release ([docs/decisions/0015-multiqc.md](docs/decisions/0015-multiqc.md)).

With `-r`, `profile` also counts the bases of the reference just outside each end of the molecule, 10 unless `--around` says otherwise, and the summary file has the bases of the reference sequences that the reads are on, to compare them with.

With `--emit mapdamage-2.2.3`, `profile` also writes four tables of mapDamage 2.2.3, `misincorporation.txt` and the three that MultiQC reads, `lgdistribution.txt`, `5pCtoT_freq.txt` and `3pGtoA_freq.txt`, and with `-r` a fifth, `dnacomp.txt`, counted by mapDamage's rules in the same pass, into `results/compat/mapdamage/results_<input>/`.

`profile` leaves out duplicates and secondary, supplementary and QC-fail reads unless `--exclude-flags` says otherwise, does not count soft-clipped bases, and counts insertions and deletions. `--require-flags`, `--min-mapq`, `--only-merged`, `--min-length` and `--max-length` leave out more reads, and `--min-baseq` leaves out bases of a lower quality, as mapDamage's `--min-basequal` does; how many reads were left out for which reason is in the summary file and the report. The files are described in [docs/profile-output.md](docs/profile-output.md). Every difference from DamageProfiler 1.1, in either command, and from the tables of mapDamage 2.2.3 is listed in [docs/deviations.md](docs/deviations.md).

## Validation status

No comparison of speed or memory with the original tools has been measured yet. How this tool's own time changes with the number of threads, on three files and one machine, is in [docs/decisions/0007-speed.md](docs/decisions/0007-speed.md), and how it was before that work in [docs/decisions/0002-threads.md](docs/decisions/0002-threads.md). This section lists, per feature, the version of the original it was compared with, the datasets, the commands and the date.

| Feature | Compared with | Data | Result | Date |
| --- | --- | --- | --- | --- |
| `legacy`: the nine text files and `dmgprof.json` | DamageProfiler 1.1 with OpenJDK 11, Bioconda build `1.1-2`, from the container pinned in `reference-tools/manifest.toml` | 30 runs on the synthetic SAM files in `tests/fixtures` (1 to 60 reads each), with the arguments in `tests/golden/damageprofiler/*/case.toml` | Identical bytes in 338 of 340 files. The two that differ are `lgdistribution.txt` and `dmgprof.json` of one run in which the Java tool counts a read's length twice (D-17) | 2026-12-18 |
| `legacy`: the eight plot files and the summary of several species | DamageProfiler 1.1 for the names; the tables of the same run for what is drawn | The 30 recorded runs above for the names; `basic.sam`, `indels.sam`, `flags.sam`, `prefix_refs.sam` and `two_refs.sam` with the plot options and species lists for the rest | The same names in the same folders as the Java tool's, the summary PDF of several species included. Every point of every curve is the frequency of its table and every column the count of its length or edit distance. Every row of the summary's overview has the reads and frequencies of the tables of its folder, and every page of the summary shows the texts of its folder's plots. The PDF files are checked for their structure. How the plots look is checked by eye only | 2026-12-20 |
| `legacy` on real data: the same ten files, and what MultiQC reads from them | The same, and MultiQC 1.35, pinned in the same file | 25 runs on 10 public alignment files of 197 to 2.9 million reads and on 8 files derived from them: ancient human shotgun data, mammoth mitochondrial captures with and without UDG treatment, a human mitochondrial genome with soft clips, a modern genome; bwa aln, bwa mem, minimap2 and STAR; SAM, BAM and CRAM 3.0; reference bases from `MD` tags and from a FASTA file. The arguments are in [tests/differential/runs.toml](tests/differential/runs.toml) | Identical bytes in 290 of 290 files. In one run this tool writes a folder that the Java tool does not, for a reference name without reads (D-11). MultiQC parses the same data from the output of both tools, for 26 samples. The record with commands and checksums is [tests/differential/record.md](tests/differential/record.md) | 2026-12-19 |
| `profile`: counts, substitution frequencies, lengths, base composition | The same | The 5 of those runs whose reads have no clipped bases, insertions, deletions or filtered flags, where both tools should count alike | The same numbers as in `misincorporation.txt`, `5pCtoT_freq.txt`, `3pGtoA_freq.txt`, `lgdistribution.txt` and `DNA_composition_sample.txt`. Edit distances equal the `NM` tags of the test files | 2026-12-18 |
| More than 2^31 reads: counts and memory | This tool on a single copy of the input. DamageProfiler 1.1 was not run at this size | `profile`, `legacy --compat fixed` and `legacy` with 16 threads on the 125,285 records of `jk2067` given 17,141 times over as one BAM stream: 2,147,510,185 records | Every count is 17,141 times that of the single copy, and every frequency is the same to the last digit. Peak memory 23 to 25 MB, against 19 to 22 MB for the single copy. The record is [tests/scale/record.md](tests/scale/record.md) | 2026-12-19 |
| `profile --by`: reads per reference sequence, sample, library and read group | DamageProfiler 1.1 with `-s` and `-sf` for the reference sequence; for the rest, this tool on the reads of each group alone | `--by reference` on the 2 recorded runs in which the Java tool wrote a folder per name. Nine lists of keys on 6,000 generated reads with six read groups, also with 2, 3 and 16 threads; `legacy` with a list of six names on 3,000 of them | The rows of a reference sequence hold the numbers of the Java tool's `misincorporation.txt` and `lgdistribution.txt` for that name. Every group has the counts of a run on its reads alone, and the groups add up to all reads | 2026-12-19 |
| `profile --subsample` and `--max-reads`: fewer reads | This tool on a file that holds those reads alone | 6,000 generated reads as SAM and BAM, some left out for a flag, some skipped, some sharing a name; five fractions and seeds, twelve numbers of reads, both together, with and without `--by reference`; each with 1, 2, 3 and 16 threads and batches of 1 to 512 records | The same counters, groups, left-out and skipped reads as the run on the file with those reads alone. With `--max-reads` the run reads exactly up to the read that makes the number. The hash that chooses the reads gives the values published for SipHash-2-4 | 2026-12-19 |
| CRAM input: the same records, and the same output | The SAM file each CRAM file was written from; DamageProfiler 1.1 as above for CRAM 3.0 | 32 CRAM files of samtools 1.25 in versions 3.0 and 3.1 with its profiles and options, and 140 files written from ten SAM files by samtools 1.3.1 to 1.16.1, Picard 2.18.9, 2.27.4 and 3.5.0, scramble of io_lib 1.15.1 and cramtools 3.0, each from a pinned container. Both commands on 20 of them with 1, 2 and 16 threads. Three files of 1,197 to 2.9 million real reads as CRAM 3.0 with `-r` | Every file gives the records of its SAM file, apart from what its writer leaves out; both commands give the files, messages and exit code of the run on the SAM file. On the three real files, identical bytes to the Java tool's output in every file, and MultiQC parses the same data. DamageProfiler 1.1 does not read CRAM 3.1, so that version is compared with SAM only. The evidence is in [docs/decisions/0005-cram.md](docs/decisions/0005-cram.md) | 2026-12-19 |
| `profile --references` and `--regions`: the reads of some places | samtools 1.25 (`view -L`, and `view -e` for names), for which reads are chosen; this tool on a file that holds those reads alone, for the counts; this tool without the index, for the index | 1,496 generated reads on four sequences as SAM, BAM and CRAM, with four BED files and two lists of names; 22 reads at the edges of regions. Each with 1 to 16 threads, with `.bai`, `.csi` and `.crai` and without. 1,250 made-up selections against the indexes. The indexes that samtools writes for 151 CRAM files of samtools 1.3.1 to 1.25, Picard, scramble and cramtools. A real file of 2.9 million records as BAM and CRAM with three BED files | The reads that a selection holds are the reads that samtools took, one by one, and the counts are those of a file with these reads alone. With an index the files are the same byte for byte, every read is found, and none twice. On the real file the number of records is that of `samtools view -c -L` for each BED file. Not tried: indexes written by other programs than samtools 1.25. The evidence is in [docs/decisions/0006-places.md](docs/decisions/0006-places.md) | 2026-12-19 |
| `profile` read filters | This tool on a copy of the input without the reads that the test's own code leaves out; samtools 1.25 for how flags and mapping qualities are read | 3,000 generated reads with flags of pairs, unmapped and supplementary reads, mapping qualities 0 to 60 and 255, merged names and names that only look like them, and qualities 2 to 41 or none; ten combinations of the filters, also with 3 threads | The same tables as the run on the copy, and the reasons counted as the test counts them. With `--min-baseq`, as many counts fewer at the 5' end as the qualities say, and nothing else changed. The evidence is in [docs/decisions/0016-read-filters.md](docs/decisions/0016-read-filters.md) | 2026-12-20 |
| `profile --emit mapdamage-2.2.3`: `misincorporation.txt`, `lgdistribution.txt`, `5pCtoT_freq.txt`, `3pGtoA_freq.txt`, and with `-r` `dnacomp.txt` | mapDamage 2.2.3 with Python 3.12.11 and R 4.4.2, Bioconda build `2.2.3--py312h4711d71_0`, from the container pinned in `reference-tools/manifest.toml`; MultiQC 1.35 | 11 runs on synthetic SAM files in `tests/fixtures`, with the arguments in `tests/golden/mapdamage/*/case.toml`; 7 runs on real data of 197 to 5,640 reads: two mammoth mitochondrial captures, one also without `MD` tags and once with `-Q 20`, bwa mem with pairs, hard clips and duplicates, minimap2 on SARS-CoV-2. 16,888 fractions written by the R of the same container | The tables are mapDamage's in 8 of the 11 runs on the fixtures and in all 7 runs on real data, 35 tables, but for the first line, which names this tool, and the order of the rows of `lgdistribution.txt`. The other three show D-23 to D-25. MultiQC parses the same data from both. Every fraction is written as R writes it. The evidence is in [docs/decisions/0017-mapdamage-tables.md](docs/decisions/0017-mapdamage-tables.md) and, for `dnacomp.txt`, [docs/decisions/0018-reference-flanks.md](docs/decisions/0018-reference-flanks.md) | 2026-12-20 |
| `--threads`: the same output for any number | This tool with one thread | Both commands with 1, 2, 3 and 16 threads on every file in `tests/fixtures` with every reference file there, on 20,000 generated reads as SAM and BAM, and on that BAM file cut off, damaged and with reads that cannot be used; `legacy` with 8 threads in each of the 25 runs on real data above | The same files, messages and exit code, and for a run that fails the same error | 2026-12-19 |
| The same output on every platform | This tool's release build on another platform | Both commands in 1,803 runs: every file in `tests/fixtures` without a reference and with each reference file there, also with `profile --emit mapdamage-2.2.3`, `profile --around 25 --by reference`, `profile --regions` with the BED files there, and 20,000 generated reads with the options that change what is counted, also on a generated reference. On Linux x86_64, Linux aarch64 and macOS arm64 in CI; on one Mac, an x86_64 build under Rosetta 2 against the arm64 build, also in the 50 runs on real data | The same files, messages and exit codes | 2026-12-20 |

The comparisons on the synthetic files run with `cargo test -p damageprofiler-rs`; `cargo xtask golden --check damageprofiler` shows that the stored Java output is what the container produces, and `cargo xtask golden --check mapdamage` the same for mapDamage. The runs on real data are carried out by `cargo xtask differential`, which runs DamageProfiler and mapDamage each time; a scheduled workflow does both every night. The run above 2^31 reads is `cargo xtask scale`, which takes about ten minutes and is started by hand. The comparison between platforms is `cargo xtask determinism`, which CI runs for every pull request. Not compared on real data yet: other organisms, library types and sequencing platforms, the mappers bowtie2, MALT, strobealign and mapAD, and CRAM files of writers other than samtools larger than a few thousand reads. [docs/datasets.md](docs/datasets.md) says which data is planned for each.

## Credits and citation

This project reimplements methods published by others. If you use it, please cite the original tools as well; the references are in [CREDITS.md](CREDITS.md) and [CITATION.cff](CITATION.cff).

## Use of AI

This project is developed with AI assistance, following the principles at [rewrites.bio](https://rewrites.bio/).

- **Tools and role.** Claude (Anthropic), used through Claude Code, surveyed the original tools, drafted the plan, and writes code, tests and documentation. A human maintainer approves the plan, decides the open points and reviews the work.
- **How correctness is verified.** Expected outputs come only from running the pinned original tools on real data; they are never written or generated by an AI. The comparison rules are in [PLAN.md](PLAN.md), section 6.
- **Where validation is thin.** `legacy` is compared with DamageProfiler 1.1 on the data in the table above and on nothing else: ancient human and mammoth data, a few small modern files, four mappers, SAM, BAM and CRAM 3.0. CRAM 3.1 and CRAM files of other writers than samtools 1.25 are compared with the SAM or BAM file they were written from, by this tool alone. What is missing is listed under the table. `profile` has rules of its own, so only the part of its numbers where the rules agree has an original to be compared with; the rest is tested on inputs built by hand. The tables of mapDamage are compared with mapDamage 2.2.3 on small files only, because mapDamage needs a FASTA file with every sequence of the header and the larger files of the suite name 86. The rows on threads and on more than 2^31 reads compare this tool with itself, and so does the row on groups except for the reference sequence; grouping by read group has not been run on real data with more than three read groups. Speed and memory have not been compared with any original tool. Of the findings about the original tools, most of those for DamageProfiler 1.1 and the counting behaviour of mapDamage2 and PMDtools are confirmed by running them; mapDamage2's Bayesian step and rescaling and the PMDtools library modes still come from reading the source only. The record is in [docs/research/reference-tools.md](docs/research/reference-tools.md), section 8.

## Licence

GPL-3.0-or-later, see [LICENSE](LICENSE). DamageProfiler and PMDtools are GPL-3.0; mapDamage2 is MIT.
