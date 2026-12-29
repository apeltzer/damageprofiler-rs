# Validation report

What was compared with the original tools, on which data, with what result, and what was not. A claim here is about one version of one tool and about the data named with it.

## In short

| Output | Compared with | Result |
| --- | --- | --- |
| `legacy`, text files and `dmgprof.json` | DamageProfiler 1.1 | The same bytes in 290 of 290 files on real data |
| `profile --emit mapdamage-2.2.3` | mapDamage 2.2.3 | The same tables in 7 of 7 runs on real data, but for their first line and the order of the lengths |
| `profile --emit pmdtools-0.60` | PMDtools 0.60 | The same files where PMDtools reads the reads rightly. Else a frequency differs by at most 0.0054 |
| `score --compat pmdtools-0.60` | PMDtools 0.60 | The same scores to the last decimal |
| `score --library ss` | pmdshodh 0.4.2 | The same scores, but not those of PMDtools |
| `rescale --compat mapdamage-2.2.3` | mapDamage 2.2.3 | The same qualities, but for reads with skipped regions |
| `trim --compat bamutil-1.0.15` | bamUtil 1.0.15 | The same reads, but for reads that bamUtil cannot clip |
| `fit` | Simulations with known parameters | With 100,000 reads, every parameter within 0.007 of the truth |
| `fit --mcmc` | mapDamage 2.2.3 | With `--jukes-cantor`, means within 0.04 posterior standard deviations. With HKY85 the estimates differ, since mapDamage's matrix is transposed |
| `profile` with its own rules | All of these | The same numbers where the rules agree. Every difference has [an entry of its own](deviations.md) |

Real data in one record, [tests/differential/record.md](../tests/differential/record.md) of 2026-12-28: 64 runs of five original tools, with 345 of 357 files identical. The other 12 show registered deviations.

## Known gaps

- **Single-stranded libraries without UDG treatment** were tested on simulated reads only. No public dataset was found that shows this damage ([datasets](datasets.md#what-is-missing)).
- **The effect on results downstream was not measured**: whether variants are called better after `rescale` or `trim`, or which threshold of `score` is best.
- **The model of `fit` was checked on simulations and against mapDamage**, not on samples whose damage is known in another way.
- **`theta` is 2% too low on average**, here as in mapDamage ([decision 0031](decisions/0031-validation-of-the-fits.md)).
- **Mappers:** nothing mapped with MALT, strobealign or mapAD was compared. bowtie2 is covered by one benchmark input.
- **CRAM files of other writers than samtools** were compared up to a few thousand reads.
- **Plots** hold the numbers of the tables, which is tested. How they look was checked by eye.
- **Platforms:** Linux on x86_64 and aarch64 and macOS on arm64. Windows was not tried.
- **pmdshodh 0.5.0** came out on 2026-12-28. The comparisons are with 0.4.2.

## Original tools

Each runs from a container whose digest is in [reference-tools/manifest.toml](../reference-tools/manifest.toml). A recorded case holds the command, the checksums of its input and the output, under [tests/golden](../tests/golden).

| Name in the manifest | What it is | Version | Build | Recorded cases |
| --- | --- | --- | --- | ---: |
| `damageprofiler` | DamageProfiler | 1.1 | `1.1--hdfd78af_2` | 47 |
| `java11` | The Java of that container, for how it writes numbers | 11.0.9.1 | `1.1--hdfd78af_2` | 5 |
| `mapdamage` | mapDamage | 2.2.3 | `2.2.3--py312h4711d71_0` | 14 |
| `mapdamage-rescale` | The rescaling of mapDamage alone | 2.2.3 | `2.2.3--py312h4711d71_0` | 5 |
| `r` | The R of that container, for how it writes numbers and for the damage model | 4.4.2 | `2.2.3--py312h4711d71_0` | 5 |
| `pmdtools` | PMDtools | 0.60 | `0.60--hdfd78af_5` | 62 |
| `python` | The Python of that container, for how it writes numbers | 3.9.7 | `0.60--hdfd78af_5` | 1 |
| `samtools` | samtools `faidx` and `calmd` | 1.25 | `1.25--h9dcdb79_0` | 21 |
| `bamutil` | `trimBam` of bamUtil | 1.0.15 | `1.0.15--h5ca1c30_7` | 11 |
| `bedtools` | `maskfasta` of bedtools | 2.31.1 | `2.31.1--h13024bc_3` | 3 |
| `pmdshodh` | pmdshodh | 0.4.2 | `0.4.2--hfa8f182_0-amd64` | 19 |
| `pydamage` | PyDamage | 1.0 | `1.0--pyhdfd78af_0` | 2 |
| `metadmg` | metaDMG, for the simulations | 0.5.4 | `0.5.4--h68bad1c_0` | 0 |
| `multiqc` | MultiQC, in the runs on real data | 1.35 | `1.35--pyhdfd78af_2` | 0 |
| `mapdamage2prof` | `mapDamage2prof` of gargammel | 1.3.1 | `1.3.1--hd7584cf_0-amd64` | 14 |
| `deamsim` | `deamSim` of gargammel | 1.3.1 | `1.3.1--hd7584cf_0-amd64` | 4 |

ngsBriggs and pmd-mask have no such container. Their scripts in [tests/validation](../tests/validation) name the commit they build.

## How to repeat it

| Command | What it does | When it runs |
| --- | --- | --- |
| `cargo test --workspace` | Compares this tool with the recorded output | Every pull request |
| `cargo xtask golden --check` | Runs the original tools again and compares them with the recorded output | Every night, and for a pull request that changes the comparison |
| `cargo xtask differential` | Runs the original tools and this one on real data | The same |
| `cargo xtask determinism` | Lists checksums of what this tool writes, to compare platforms | Every pull request |
| `cargo xtask scale` | Runs more than 2^31 reads | By hand |
| [`tests/validation/fits/run.sh`](../tests/validation/fits/run.sh) | Simulates reads and runs five programs on them | By hand |
| [`tests/validation/pmd-mask/run.sh`](../tests/validation/pmd-mask/run.sh) | Builds pmd-mask and compares it with `trim` | By hand |

`golden` and `differential` need Docker.

## The evidence

### `legacy`

#### Text files on synthetic reads

`legacy`: the nine text files and `dmgprof.json`.

- **Compared with:** DamageProfiler 1.1 with OpenJDK 11, Bioconda build `1.1-2`, from the container pinned in `reference-tools/manifest.toml`
- **Data:** 30 runs on the synthetic SAM files in `tests/fixtures` (1 to 60 reads each), with the arguments in `tests/golden/damageprofiler/*/case.toml`
- **Result:** Identical bytes in 338 of 340 files. The two that differ are `lgdistribution.txt` and `dmgprof.json` of one run in which the Java tool counts a read's length twice (D-17)
- **Date:** 2026-12-18

#### Plot files

`legacy`: the eight plot files and the summary of several species.

- **Compared with:** DamageProfiler 1.1 for the names; the tables of the same run for what is drawn
- **Data:** The 30 recorded runs above for the names; `basic.sam`, `indels.sam`, `flags.sam`, `prefix_refs.sam` and `two_refs.sam` with the plot options and species lists for the rest
- **Result:** The same names in the same folders as the Java tool's, the summary PDF of several species included. Every point of every curve is the frequency of its table and every column the count of its length or edit distance. Every row of the summary's overview has the reads and frequencies of the tables of its folder, and every page of the summary shows the texts of its folder's plots. The PDF files are checked for their structure. How the plots look is checked by eye only
- **Date:** 2026-12-20

#### Real data, and MultiQC

`legacy` on real data: the same ten files, and what MultiQC reads from them.

- **Compared with:** DamageProfiler 1.1 from the same container, and MultiQC 1.35
- **Data:** 25 runs on 10 public alignment files of 197 to 2.9 million reads and on 8 files derived from them: ancient human shotgun data, mammoth mitochondrial captures with and without UDG treatment, a human mitochondrial genome with soft clips, a modern genome; bwa aln, bwa mem, minimap2 and STAR; SAM, BAM and CRAM 3.0; reference bases from `MD` tags and from a FASTA file. The arguments are in [tests/differential/runs.toml](../tests/differential/runs.toml)
- **Result:** Identical bytes in 290 of 290 files. In one run this tool writes a folder that the Java tool does not, for a reference name without reads (D-11). MultiQC parses the same data from the output of both tools, for 26 samples. The record with commands and checksums is [tests/differential/record.md](../tests/differential/record.md)
- **Date:** 2026-12-19, repeated 2026-12-28

### `profile`

#### Counts, frequencies, lengths and composition

`profile`: counts, substitution frequencies, lengths, base composition.

- **Compared with:** DamageProfiler 1.1 from the same container
- **Data:** The 5 of the 30 [runs on synthetic reads](#text-files-on-synthetic-reads) whose reads have no clipped bases, insertions, deletions or filtered flags, where both tools should count alike
- **Result:** The same numbers as in `misincorporation.txt`, `5pCtoT_freq.txt`, `3pGtoA_freq.txt`, `lgdistribution.txt` and `DNA_composition_sample.txt`. Edit distances equal the `NM` tags of the test files
- **Date:** 2026-12-18

#### Edit distances and identities

`profile`: `edit_distance.tsv` and `identity.tsv`.

- **Compared with:** samtools 1.25 `calmd`, Bioconda build `1.25--h9dcdb79_0`, from the container pinned in `reference-tools/manifest.toml`; the `NM` tags of the aligner
- **Data:** 8 runs of `calmd` on synthetic SAM files with their references, with the arguments in `tests/golden/samtools/calmd-*/case.toml` but `calmd-library-masked*`: substitutions, insertions, deletions, clips, skipped regions, `N` and ambiguity codes. 4 real files of 1,197 to 2,885,340 reads: two ancient human files, a mammoth mitochondrial capture and a modern human chromosome, one also with its FASTA
- **Result:** The edit distances and identities are those of samtools' `NM` tags in 7 of the 8 runs; in the eighth, samtools takes `R` over `R` as a match and this tool as a mismatch. On real data the same as the aligner's `NM` tags in 3 files. In the fourth, 165 reads clipped at the ends of a circular mitochondrial genome carry tags that still describe the whole read; on its other 204,493 reads they are the same. The evidence is in [decisions/0021-identity.md](decisions/0021-identity.md)
- **Date:** 2026-12-21

#### Pairs

`profile`: reads of pairs as the ends of their fragments.

- **Compared with:** This tool on the whole molecules the pairs were cut from; samtools 1.25, Bioconda build `1.25--h9dcdb79_0`, from the container pinned in `reference-tools/manifest.toml`, for the template lengths and flags of real pairs
- **Data:** 1,000 synthetic molecules of 40 to 80 bases with damage at both ends, each cut into a proper pair of 35-base reads, with the reference bases from the tags and from the FASTA, by group, with UDG-half, with 3 threads and with length filters. 5 real paired files of 200 to 2,931,500 records: bwa mem, bwa mem with duplicates, STAR, minimap2, and a modern human chromosome
- **Result:** The pairs give the counts, frequencies, base composition, flanks and lengths of the molecules byte for byte. On real data, the lengths are the template lengths of the first reads of proper pairs that samtools gives, and the reads on each strand and the numbers of first and last reads are samtools' counts for their flags. The evidence is in [decisions/0022-pairs.md](decisions/0022-pairs.md)
- **Date:** 2026-12-21

#### Library and treatment

`profile --library` and `--treatment`: the damage of the library in the summary file.

- **Compared with:** PMDtools 0.60 with Python 3.9.7, Bioconda build `0.60--hdfd78af_5`, from the container pinned in `reference-tools/manifest.toml`; samtools 1.25 to give PMDtools the reads it should count
- **Data:** 7 runs on two synthetic SAM files, with the arguments in `tests/golden/pmdtools/library-*/case.toml` but `library-masked-*`: 1,000 reads whose damage depends on the CpG context and on both ends, and two reads at which PMDtools takes the context from elsewhere. 8 runs on real data: `--deamination` plain, with `--UDGhalf` and with `--CpG`, and `--platypus`, on 121,034 reads of ancient human data after full UDG and 201,983 reads of an ancient human mitochondrial genome, both from bwa aln, filtered to the reads that PMDtools counts
- **Result:** For a double-stranded library without treatment, with UDG-half and with full UDG, and for the `C>T` at the 3' end of a single-stranded library without treatment, the frequencies are PMDtools' to its last decimal at all 30 positions of both ends, on the synthetic file and on the real data. Apart from one curve: with full UDG, the `C>T` at the 5' end of the real data differs by up to 0.0054, because PMDtools `--CpG` takes the base after a `C` from the read and not from the reference (D-27). The two reads show it and D-28. A single-stranded library after UDG is not counted by PMDtools and is checked against `counts.tsv` of the same run. The evidence is in [decisions/0019-library-and-treatment.md](decisions/0019-library-and-treatment.md)
- **Date:** 2026-12-20

#### The kind of library that the damage shows

`profile`: the kind of library that the damage shows.

- **Compared with:** pmdshodh 0.4.2 `damage`, Bioconda build `0.4.2--hfa8f182_0`, from the container pinned in `reference-tools/manifest.toml`
- **Data:** Seven synthetic libraries of 8,000 reads each: double-stranded untreated, UDG-half and full UDG, single-stranded untreated and UDG-half, single-stranded with reads of 26 to 34 bases, and modern reads; two of them run with the wrong kind; eight more fixtures with clips, insertions, deletions, flags and pairs
- **Result:** The calls, whether they agree with the options, the rates and the numbers of sites are pmdshodh's bit for bit, apart from the background of the reads shorter than 35 bases (D-36) and a `C` before a deletion (D-37); with `--pairs reads` for pairs, and with `--exclude-flags unmapped` for flagged reads, which pmdshodh scores. The evidence is in [decisions/0024-library-check.md](decisions/0024-library-check.md)
- **Date:** 2026-12-21

#### Groups of reads

`profile --by`: reads per reference sequence, sample, library and read group.

- **Compared with:** DamageProfiler 1.1 with `-s` and `-sf` for the reference sequence; for the rest, this tool on the reads of each group alone
- **Data:** `--by reference` on the 2 recorded runs in which the Java tool wrote a folder per name. Nine lists of keys on 6,000 generated reads with six read groups, also with 2, 3 and 16 threads; `legacy` with a list of six names on 3,000 of them
- **Result:** The rows of a reference sequence hold the numbers of the Java tool's `misincorporation.txt` and `lgdistribution.txt` for that name. Every group has the counts of a run on its reads alone, and the groups add up to all reads
- **Date:** 2026-12-19

#### Read filters

`profile` read filters.

- **Compared with:** This tool on a copy of the input without the reads that the test's own code leaves out; samtools 1.25 for how flags and mapping qualities are read
- **Data:** 3,000 generated reads with flags of pairs, unmapped and supplementary reads, mapping qualities 0 to 60 and 255, merged names and names that only look like them, and qualities 2 to 41 or none; ten combinations of the filters, also with 3 threads
- **Result:** The same tables as the run on the copy, and the reasons counted as the test counts them. With `--min-baseq`, as many counts fewer at the 5' end as the qualities say, and nothing else changed. The evidence is in [decisions/0016-read-filters.md](decisions/0016-read-filters.md)
- **Date:** 2026-12-20

#### Reads of some places

`profile --references` and `--regions`: the reads of some places.

- **Compared with:** samtools 1.25 (`view -L`, and `view -e` for names), for which reads are chosen; this tool on a file that holds those reads alone, for the counts; this tool without the index, for the index
- **Data:** 1,496 generated reads on four sequences as SAM, BAM and CRAM, with four BED files and two lists of names; 22 reads at the edges of regions. Each with 1 to 16 threads, with `.bai`, `.csi` and `.crai` and without. 1,250 made-up selections against the indexes. The indexes that samtools writes for 151 CRAM files of samtools 1.3.1 to 1.25, Picard, scramble and cramtools. A real file of 2.9 million records as BAM and CRAM with three BED files
- **Result:** The reads that a selection holds are the reads that samtools took, one by one, and the counts are those of a file with these reads alone. With an index the files are the same byte for byte, every read is found, and none twice. On the real file the number of records is that of `samtools view -c -L` for each BED file. Not tried: indexes written by other programs than samtools 1.25. The evidence is in [decisions/0006-places.md](decisions/0006-places.md)
- **Date:** 2026-12-19

#### Fewer reads

`profile --subsample` and `--max-reads`: fewer reads.

- **Compared with:** This tool on a file that holds those reads alone
- **Data:** 6,000 generated reads as SAM and BAM, some left out for a flag, some skipped, some sharing a name; five fractions and seeds, twelve numbers of reads, both together, with and without `--by reference`; each with 1, 2, 3 and 16 threads and batches of 1 to 512 records
- **Result:** The same counters, groups, left-out and skipped reads as the run on the file with those reads alone. With `--max-reads` the run reads exactly up to the read that makes the number. The hash that chooses the reads gives the values published for SipHash-2-4
- **Date:** 2026-12-19

#### Masked positions

`profile --mask-bed`: reference positions taken as `N`.

- **Compared with:** bedtools 2.31.1 `maskfasta`, Bioconda build `2.31.1--h13024bc_3`, and on the masked reference samtools 1.25 `calmd`, PMDtools 0.60 and mapDamage 2.2.3, from the containers pinned in `reference-tools/manifest.toml`
- **Data:** The 1,000 synthetic reads of `library.sam` with a BED file of single sites every 37 bases and stretches that overlap or touch, 186 positions in 108 regions once joined, and with those of its lines that follow no `C` and come before no `G`; the same reads cut into pairs; two lines without a position
- **Result:** With the reference bases from the tags and from the FASTA, the counts, frequencies, composition, flanks and lengths are those of the masked reference byte for byte, and so are the tables of mapDamage and PMDtools' `deamination.txt` without treatment. With `--CpG`, PMDtools' where no masked position is next to a `C` or `G`; next to one, PMDtools takes the context from the read (D-27). The edit distances and identities are those without the mask. For a line without a position bedtools masks two, and this tool none (D-35). The evidence is in [decisions/0023-mask.md](decisions/0023-mask.md)
- **Date:** 2026-12-21

### `profile --emit`

#### Tables of mapDamage

`profile --emit mapdamage-2.2.3`: `misincorporation.txt`, `lgdistribution.txt`, `5pCtoT_freq.txt`, `3pGtoA_freq.txt`, and with `-r` `dnacomp.txt`.

- **Compared with:** mapDamage 2.2.3 with Python 3.12.11 and R 4.4.2, Bioconda build `2.2.3--py312h4711d71_0`, from the container pinned in `reference-tools/manifest.toml`; MultiQC 1.35
- **Data:** 13 runs on synthetic SAM files in `tests/fixtures`, one of them against a masked reference, with the arguments in `tests/golden/mapdamage/*/case.toml`; 7 runs on real data of 197 to 5,640 reads: two mammoth mitochondrial captures, one also without `MD` tags and once with `-Q 20`, bwa mem with pairs, hard clips and duplicates, minimap2 on SARS-CoV-2. 16,888 fractions written by the R of the same container
- **Result:** The tables are mapDamage's in 10 of the 13 runs on the fixtures and in all 7 runs on real data, 35 tables, but for the first line, which names this tool, and the order of the rows of `lgdistribution.txt`. The other three show D-23 to D-25. MultiQC parses the same data from both. Every fraction is written as R writes it. The evidence is in [decisions/0017-mapdamage-tables.md](decisions/0017-mapdamage-tables.md) and, for `dnacomp.txt`, [decisions/0018-reference-flanks.md](decisions/0018-reference-flanks.md)
- **Date:** 2026-12-20

#### Programs that read the tables of mapDamage

`profile --emit mapdamage-2.2.3`: the programs that read the tables.

- **Compared with:** gargammel 1.3.1 `mapDamage2prof` and `deamSim -mapdamage`, Bioconda build `1.3.1--hd7584cf_0`, from the container pinned in `reference-tools/manifest.toml`; MultiQC 1.35
- **Data:** The `misincorporation.txt` of mapDamage 2.2.3 and of this tool for the same synthetic reads: 1,000 reads with damage at both ends, reads on two reference sequences, and reads with qualities of every value counted with `-Q 20`; `mapDamage2prof` with `-single`, `-double` and `-both`, `deamSim` with both protocols and a fixed seed on 500 fragments. The tables of the 7 runs on real data above, with the same programs
- **Result:** gargammel writes the same profiles and the same damaged fragments from both tables, byte for byte, and on the tables of `-Q 20` and `--min-baseq 20` stops alike, as it takes their fourth line, a comment, for the column names. MultiQC parses the same data from both. pmd-mask 0.3.2 finds the same lengths and masks the same bases with both tables ([decision 0038](decisions/0038-differential-reads.md)). The evidence is in [decisions/0025-downstream.md](decisions/0025-downstream.md)
- **Date:** 2026-12-21

#### Files of PMDtools

`profile --emit pmdtools-0.60`: `deamination.txt`, `platypus.txt`, `first.txt`.

- **Compared with:** PMDtools 0.60 with Python 3.9.7, Bioconda build `0.60--hdfd78af_5`, from the container pinned in `reference-tools/manifest.toml`; samtools 1.25 to give PMDtools the reads that `profile` counts
- **Data:** 48 runs of `--deamination` and `--platypus` on synthetic SAM files, 3 of them with the tags of a masked reference, with the arguments in `tests/golden/pmdtools/*/case.toml`, 36 of them on nine files of a few reads that each show one property; 13 runs on real data of 1,197 to 204,658 reads, a mammoth mitochondrial capture, ancient human data after full UDG and an ancient human mitochondrial genome, with all their reads and with those of more than 30 bases with matches only. 16,888 fractions written by the Python of the same container
- **Result:** PMDtools' files byte for byte wherever its slips cannot arise: on the synthetic files in every mode and with three threads, and in 6 of the 13 runs on real data. The other 7 differ only by the deviations they state, D-27 to D-30, by at most 0.0054; the synthetic files show each of D-27 to D-33 in the rows where it arises and nowhere else. `--first` fails in PMDtools 0.60, so `first.txt` is checked against `counts.tsv`. Every fraction is written as Python writes it. The evidence is in [decisions/0020-pmdtools-files.md](decisions/0020-pmdtools-files.md)
- **Date:** 2026-12-20

### `fit`

#### Likelihood

The likelihood of the damage model that `fit` uses.

- **Compared with:** mapDamage 2.2.3 with R 4.4.2, Bioconda build `2.2.3--py312h4711d71_0`, from the container pinned in `reference-tools/manifest.toml`
- **Data:** Its functions on four recorded `misincorporation.txt` of synthetic reads, at six sets of parameters, with HKY85 and Jukes-Cantor and four kinds of nick frequencies
- **Result:** The same 192 log-likelihoods within 1e-7 when given mapDamage's matrix of substitutions, which is transposed (D-38)
- **Date:** 2026-12-27

#### Estimates and intervals

`fit`: estimates and 95% intervals.

- **Compared with:** R 4.6.2 `nlminb` and `uniroot` on the likelihood in mapDamage 2.2.3's own functions, with the matrix of substitutions the right way round (D-38). For its MCMC see [below](#posterior-distribution)
- **Data:** 2,000 synthetic reads with HKY85 and Jukes-Cantor; 12 real datasets of 197 to 2.9 million reads with HKY85; reads drawn from the model
- **Result:** The same estimates and intervals to a relative 1e-5 on the synthetic reads; at all 120 interval ends on real data the log-likelihood that R finds has dropped as it should, to 0.002; 100,000 drawn reads give each parameter within 0.01, `rho` within 0.03
- **Date:** 2026-12-27

#### Posterior distribution

`fit --mcmc`: the posterior distribution.

- **Compared with:** mapDamage 2.2.3 with R 4.4.2, Bioconda build `2.2.3--py312h4711d71_0`, from the container pinned in `reference-tools/manifest.toml`, 20 runs with each setting, as it has no seed
- **Data:** 2,000 synthetic reads (`tests/fixtures/simulated.sam`) with `--jukes-cantor`, alone and with `--diff-hangs` or `--var-disp`, and with HKY85; 50,000 draws each
- **Result:** Over 20 seeds, the means agree within 0.04 posterior standard deviations with Jukes-Cantor, and within 0.05 with HKY85, where the transposed matrix of mapDamage (D-38) moves `theta` and `rho` by 0.8%. That grows with the composition: with 38% GC, `theta` is two standard deviations apart
- **Date:** 2026-12-27

#### Probability that a substitution is damage

`fit --mcmc`: the probability that a substitution is damage.

- **Compared with:** The same 80 runs of mapDamage 2.2.3
- **Data:** The same reads and settings, 12 positions of each end
- **Result:** Within 0.005 of the mean over 20 runs with Jukes-Cantor, which is what drawing the parameters together changes (D-43); within 0.022 with HKY85, mostly from the transposed matrix (D-38). With both of mapDamage's ways, its own draws give its table to 0.001
- **Date:** 2026-12-28

#### Decay and its test

`fit`: the decay of the damage and its test.

- **Compared with:** PyDamage 1.0, Bioconda build `1.0--pyhdfd78af_0`, from the container pinned in `reference-tools/manifest.toml`
- **Data:** 13 simulated contigs of 10 to 400 reads (`tests/fixtures/decay`), 5' end, 12 and 30 positions
- **Result:** The same contigs have a q-value below 0.05; p-values within 0.02; the curves agree within the errors of both. PyDamage fits by least squares and this tool by maximum likelihood, so they are not the same
- **Date:** 2026-12-28

#### Known parameters

`fit`, `fit --mcmc` and the decay: known parameters.

- **Compared with:** The parameters given to gargammel 1.3.1; mapDamage 2.2.3, metaDMG 0.5.4 and PyDamage 1.0 from pinned containers; ngsBriggs at commit `a1239ff`
- **Data:** Six simulations of 1,000 to 100,000 reads of a double-stranded library, one without damage, 1% of the bases different from the reference, `--jukes-cantor`
- **Result:** With 100,000 reads every parameter within 0.007 of the truth. The means of mapDamage within 0.0012 of ours, the decay of metaDMG within 0.002, ngsBriggs within the intervals. `theta` is 2% too low on average, in mapDamage as here ([decision 0031](decisions/0031-validation-of-the-fits.md))
- **Date:** 2026-12-28

### Commands that write reads

#### `score`

`score`: the PMD score of a read.

- **Compared with:** PMDtools 0.60 with Python 3.9.7, Bioconda build `0.60--hdfd78af_5`, and pmdshodh 0.4.2, from the containers pinned in `reference-tools/manifest.toml`; for the real data the script of that PMDtools container with Python 3.15
- **Data:** 121 synthetic reads with one property each and three older files, with the arguments in `tests/golden/pmdtools/scores*/case.toml`; 64,654 reads of real data, ancient human and mammoth. Double- and single-stranded, each without treatment, with UDG-half and with full UDG; no single-stranded library is among the real data, so there the options only choose the formula
- **Result:** With `--compat pmdtools-0.60`, the reads and their scores are PMDtools' to the last decimal in every run. Without it, a double-stranded library without treatment has the same scores on the real data, and the synthetic reads differ by D-29, D-32 and D-46 to D-48. After UDG, 2.2 to 6.0% of the real reads differ, by the context at their edges and next to insertions and deletions (D-28, D-30). A single-stranded library has the scores of pmdshodh, not those of PMDtools (D-49), but for the last base after UDG-half (D-65). Runs on real data are repeated every night ([tests/differential/record.md](../tests/differential/record.md)). The evidence is in [decisions/0034-pmd-score.md](decisions/0034-pmd-score.md) and [0038](decisions/0038-differential-reads.md)
- **Date:** 2026-12-28

#### `rescale`

`rescale`: lower base qualities where damage is likely.

- **Compared with:** mapDamage 2.2.3 with Python 3.12.11, Bioconda build `2.2.3--py312h4711d71_0`, from the container pinned in `reference-tools/manifest.toml`
- **Data:** mapDamage's own test, and 154 reads of every shape, 2,000 simulated reads and reads with skipped regions, with the arguments in `tests/golden/mapdamage-rescale/*/case.toml`. 99,714 reads of the fixtures and of real data: ancient mammoth, modern human DNA in pairs and RNA
- **Result:** With `--compat mapdamage-2.2.3` the same qualities and tags for every read, but for reads with skipped regions, where mapDamage compares the wrong bases (D-52). Without it, the same for reads that are neither clipped nor of a pair. That a variant caller does better with the result was not tested. The evidence is in [decisions/0035-rescale.md](decisions/0035-rescale.md)
- **Date:** 2026-12-28

#### `trim`

`trim`: mask or soft-clip the ends of reads.

- **Compared with:** bamUtil 1.0.15 `trimBam`, Bioconda build `1.0.15--h5ca1c30_7`, from the container pinned in `reference-tools/manifest.toml`; for the tags samtools 1.25 `calmd`
- **Data:** 59 reads of every shape and 2,000 simulated ones, with the arguments in `tests/golden/bamutil/*/case.toml`. 940,660 reads of real data, masked and clipped: modern human DNA in pairs, RNA, a virus, ancient human and mammoth
- **Result:** With `--compat bamutil-1.0.15` the same reads, but for reads with `=` or `X`, which trimBam cannot clip (D-58). Without it, the differences are D-57 to D-63, and the `MD` and `NM` tags are those of `calmd`. `--only-damage` masks the bases that pmd-mask 0.3.2 masks with the same lengths, on the 2,741 mapped reads of two mammoth captures, but for two errors of pmd-mask (D-66, D-67). The lengths for a UDG treatment are common choices and were not tested. The evidence is in [decisions/0036-trim.md](decisions/0036-trim.md) and [0038](decisions/0038-differential-reads.md)
- **Date:** 2026-12-28

### Every command

#### CRAM

CRAM input: the same records, and the same output.

- **Compared with:** The SAM file each CRAM file was written from; DamageProfiler 1.1 as above for CRAM 3.0
- **Data:** 32 CRAM files of samtools 1.25 in versions 3.0 and 3.1 with its profiles and options, and 140 files written from ten SAM files by samtools 1.3.1 to 1.16.1, Picard 2.18.9, 2.27.4 and 3.5.0, scramble of io_lib 1.15.1 and cramtools 3.0, each from a pinned container. Both commands on 20 of them with 1, 2 and 16 threads. Three files of 1,197 to 2.9 million real reads as CRAM 3.0 with `-r`
- **Result:** Every file gives the records of its SAM file, apart from what its writer leaves out; both commands give the files, messages and exit code of the run on the SAM file. On the three real files, identical bytes to the Java tool's output in every file, and MultiQC parses the same data. DamageProfiler 1.1 does not read CRAM 3.1, so that version is compared with SAM only. The evidence is in [decisions/0005-cram.md](decisions/0005-cram.md)
- **Date:** 2026-12-19

#### More than 2^31 reads

More than 2^31 reads: counts and memory.

- **Compared with:** This tool on a single copy of the input. DamageProfiler 1.1 was not run at this size
- **Data:** `profile`, `legacy --compat fixed` and `legacy` with 16 threads on the 125,285 records of `jk2067` given 17,141 times over as one BAM stream: 2,147,510,185 records
- **Result:** Every count is 17,141 times that of the single copy, and every frequency is the same to the last digit. Peak memory 23 to 25 MB, against 19 to 22 MB for the single copy. The record is [tests/scale/record.md](../tests/scale/record.md)
- **Date:** 2026-12-19

#### Threads

`--threads`: the same output for any number.

- **Compared with:** This tool with one thread
- **Data:** Both commands with 1, 2, 3 and 16 threads on every file in `tests/fixtures` with every reference file there, on 20,000 generated reads as SAM and BAM, and on that BAM file cut off, damaged and with reads that cannot be used; `legacy` with 8 threads in each of the 25 runs on real data above
- **Result:** The same files, messages and exit code, and for a run that fails the same error
- **Date:** 2026-12-19

#### Platforms

The same output on every platform.

- **Compared with:** This tool's release build on another platform
- **Data:** All commands in 8,855 runs of `cargo xtask determinism`: every file in `tests/fixtures` without a reference and with each reference file there, also with `profile --emit mapdamage-2.2.3`, `profile --emit pmdtools-0.60 --treatment half`, `profile --around 25 --by reference`, `profile --regions` and `--mask-bed` with the BED files there, `profile` on the kinds of library of `tests/fixtures/kinds`, and 20,000 generated reads with the options that change what is counted and with other kinds of library, also on a generated reference. On Linux x86_64, Linux aarch64 and macOS arm64 in CI; on one Mac, an x86_64 build under Rosetta 2 against the arm64 build, also in the 70 runs on real data
- **Result:** The same files, messages and exit codes
- **Date:** 2026-12-29; the real data 2026-12-21
