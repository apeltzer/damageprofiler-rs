# Differential runs on real data

Written by `cargo xtask differential --record` on 2026-12-21. Do not edit by hand: change [runs.toml](runs.toml) and run the command again.

Each run gives an original tool and this tool the same input, in directories where the input has the same path, and compares the files the original writes, byte for byte. Against DamageProfiler 1.1, `damageprofiler-rs legacy` gets the same arguments, and every file DamageProfiler writes is compared except its log and its plots. Against mapDamage 2.2.3, `damageprofiler-rs profile` writes mapDamage's tables with `--emit mapdamage-2.2.3`, and mapDamage is told to write into the folder where `profile` puts them; the tables are compared without their first line, which names the program, and the rows of `lgdistribution.txt` in the order of strand and length, since mapDamage writes them in the order it first saw them. Its plots and its log are not compared. Against PMDtools 0.60, which reads SAM on standard input and writes one table to standard output, `profile` gets the same SAM file and writes PMDtools' files with `--emit pmdtools-0.60`, and the table is compared with the file of the same name; a run can state deviations of PMDtools by which that file differs, and the record says by how much. The datasets are those of [data/datasets.toml](../../data/datasets.toml).

## Result

- 45 runs, 338 files of the original tools compared, **331 identical**: 25 runs against DamageProfiler 1.1 with 290 files, 7 against mapDamage 2.2.3 with 35 files, 13 against PMDtools 0.60 with 13 files. The runs counted 14,004,521 reads together; a file that several runs use counts in each.
- `jk2067-species-file` shows the registered deviation D-11 ([docs/deviations.md](../../docs/deviations.md)): this tool also writes 10 files in `GL000207.1/`, which DamageProfiler 1.1 does not write. The files both write are identical.
- `jk2782-pmdtools-cpg` shows the registered deviation D-27 of PMDtools ([docs/deviations.md](../../docs/deviations.md#pmdtools-060)): 8 of the 30 rows of `deamination.txt` differ, by at most 0.00264.
- `jk2067-pmdtools` shows the registered deviation D-29 of PMDtools ([docs/deviations.md](../../docs/deviations.md#pmdtools-060)): 2 of the 30 rows of `deamination.txt` differ, by at most 0.00003.
- `jk2067-pmdtools-udghalf` shows the registered deviations D-28, D-29, D-30 of PMDtools ([docs/deviations.md](../../docs/deviations.md#pmdtools-060)): 21 of the 30 rows of `deamination.txt` differ, by at most 0.00104.
- `jk2067-pmdtools-platypus` shows the registered deviations D-29, D-30 of PMDtools ([docs/deviations.md](../../docs/deviations.md#pmdtools-060)): 7 of the 30 rows of `platypus.txt` differ, by at most 0.00020.
- `jk2067-plain-pmdtools-cpg` shows the registered deviation D-27 of PMDtools ([docs/deviations.md](../../docs/deviations.md#pmdtools-060)): 29 of the 30 rows of `deamination.txt` differ, by at most 0.00542.
- `jk2134-pmdtools` shows the registered deviation D-29 of PMDtools ([docs/deviations.md](../../docs/deviations.md#pmdtools-060)): 1 of the 30 rows of `deamination.txt` differs, by at most 0.00002.
- `jk2134-plain-pmdtools-cpg` shows the registered deviation D-27 of PMDtools ([docs/deviations.md](../../docs/deviations.md#pmdtools-060)): 28 of the 30 rows of `deamination.txt` differ, by at most 0.00065.
- Every run was repeated with `--threads 8`: this tool wrote the same files and the same messages as with one thread.
- MultiQC read the 31 output folders of the runs against DamageProfiler and mapDamage without a registered deviation from both tools and reported 26 samples of DamageProfiler and 33 of mapDamage for each: its mapDamage module also reads the frequency files that DamageProfiler writes. The 20 entries of `multiqc_data.json` other than the time of the run are equal: general statistics, the data of every plot, the saved raw data and the list of sources.

- gargammel 1.3.1 read the `misincorporation.txt` of mapDamage and of this tool in the 7 runs against mapDamage without a registered deviation: `mapDamage2prof` with `-single`, `-double` and `-both`, and `deamSim -mapdamage` with the protocols `single` and `double`, seed 1, on the 500 fragments of [`tests/fixtures/downstream/fragments.fa`](../fixtures/downstream/fragments.fa). Each program ended the same way on both tables, with the same messages, and the 8 files it wrote from each table are the same for both. In `jk2782-min-baseq-mapdamage` it stopped on both tables with the same message: they have a fourth comment line, for the bases of low quality left out (mapDamage's `-Q`, `--min-baseq` of this tool), and gargammel takes the fourth line of a table for its column names.

## Tools

| Tool | Version | Container | Runtime |
| --- | --- | --- | --- |
| damageprofiler-rs | 0.0.0 | none: built from this repository with `cargo build --release` | |
| DamageProfiler | 1.1 | `quay.io/biocontainers/damageprofiler@sha256:d7374403da149d78344d543dbdfa3ac129ce9836823aedb213932c1428dab45f` (1.1--hdfd78af_2) | OpenJDK 11.0.9.1 |
| mapDamage | 2.2.3 | `quay.io/biocontainers/mapdamage2@sha256:079bce0ad68ed508d204002bb897b83862d9d6f7ba2bbca62841bdab5e0d1742` (2.2.3--py312h4711d71_0) | Python 3.12.11, R 4.4.2 |
| PMDtools | 0.60 | `quay.io/biocontainers/pmdtools@sha256:6f9ead275bcd212e37545897faee6f8040311585910930c46d5dd6c0e5885bfa` (0.60--hdfd78af_5) | Python 3.9.7 |
| samtools, for the derived inputs | 1.25 | `quay.io/biocontainers/samtools@sha256:d9652375d1cccafca56738b2c7c4fe6c5234dd798af3c3874f96f5f49f92c8a1` (1.25--h9dcdb79_0) |  |
| MultiQC | 1.35 | `quay.io/biocontainers/multiqc@sha256:ceace1ca5329886d92600c225d34a523020c163b1599403e44c8d895d2dfb2a2` (1.35--pyhdfd78af_2) | Python 3.14.7 |
| gargammel: `mapDamage2prof` and `deamSim` | 1.3.1 | `quay.io/biocontainers/gargammel@sha256:c6b97e07d39e53cb6af6759aceeff69be5b25457f728821dbb3b073ebf968733` (1.3.1--hd7584cf_0-amd64) |  |

## Runs

The command of DamageProfiler 1.1 is `damageprofiler` followed by its arguments below and `-o out/<run>`, and that of this tool `damageprofiler-rs legacy` followed by the same. The command of mapDamage 2.2.3 is `mapDamage` followed by its arguments and `-d out/<run>/compat/mapdamage/results_<input>`, where `<input>` is the name of the input without its extension, and that of this tool `damageprofiler-rs` followed by its arguments and `-o out/<run>`. The command of PMDtools 0.60 is `pmdtools` followed by its arguments, with `< input` on standard input, and its standard output is `out/<run>/compat/pmdtools/deamination.txt`, or `platypus.txt` with `--platypus`.

| Run | What it covers | Original | Its arguments | Arguments of this tool | Reads counted | Files compared | Identical |
| --- | --- | --- | --- | --- | ---: | ---: | ---: |
| `jk2067` | Ancient human, shotgun, bwa aln, single-end, full UDG; 86 reference sequences in the header, 76 of them with reads | DamageProfiler | `-i data/jk2067/JK2067.bam` | `legacy` and the same | 125,285 | 10 | 10 |
| `jk2067-downsampled` | The file the test profile of nf-core/eager starts from | DamageProfiler | `-i data/jk2067-downsampled/JK2067_downsampled_s0.1.bam` | `legacy` and the same | 12,473 | 10 | 10 |
| `jk2782-mammoth-mt` | Mitochondrial capture without UDG treatment, merged pairs; seven of eight records are unmapped | DamageProfiler | `-i data/jk2782-mammoth-mt/JK2782.mapped.bam` | `legacy` and the same | 1,197 | 10 | 10 |
| `jk2802-mammoth-mt` | Mitochondrial capture with full UDG treatment | DamageProfiler | `-i data/jk2802-mammoth-mt/JK2802.mapped.bam` | `legacy` and the same | 1,544 | 10 | 10 |
| `jk2134-ena` | Human mitochondrial genome, merged pairs, soft clips from realignment around the origin | DamageProfiler | `-i data/jk2134-ena/JK2134.MT_realigned.rmdup.bam` | `legacy` and the same | 204,658 | 10 | 10 |
| `hg00096-chr20` | Modern human without damage: 2.9 million reads of 100 bases, unmerged pairs, soft clips, bwa | DamageProfiler | `-i data/hg00096-chr20/HG00096.chrom20.bam` | `legacy` and the same | 2,924,253 | 10 | 10 |
| `jk2067-species-list` | -s with three reference names: one folder per name | DamageProfiler | `-i data/jk2067/JK2067.bam -s MT,21,X` | `legacy` and the same | 12,339 | 30 | 30 |
| `jk2067-species-file` | -sf with four names, one of them without reads | DamageProfiler | `-i data/jk2067/JK2067.bam -sf derived/species_jk2067.txt` | `legacy` and the same | 12,339 | 30 | 30 |
| `jk2067-threshold-30` | -t 30: the frequency tables stop at position 30 | DamageProfiler | `-i data/jk2067/JK2067.bam -t 30` | `legacy` and the same | 125,285 | 10 | 10 |
| `jk2802-only-merged` | -only_merged on a file with merged and unmerged reads | DamageProfiler | `-i data/jk2802-mammoth-mt/JK2802.mapped.bam -only_merged` | `legacy` and the same | 1,471 | 10 | 10 |
| `jk2134-only-merged` | -only_merged on 200,000 reads | DamageProfiler | `-i data/jk2134-ena/JK2134.MT_realigned.rmdup.bam -only_merged` | `legacy` and the same | 199,604 | 10 | 10 |
| `jk2782-with-reference` | -r on reads that have MD tags | DamageProfiler | `-i data/jk2782-mammoth-mt/JK2782.mapped.bam -r derived/Mammoth_MT_Krause.fasta` | `legacy` and the same | 1,197 | 10 | 10 |
| `jk2782-no-md` | Reads without MD tags: every reference base comes from the FASTA | DamageProfiler | `-i derived/jk2782.no_md.bam -r derived/Mammoth_MT_Krause.fasta` | `legacy` and the same | 1,197 | 10 | 10 |
| `jk2067-chr21-no-md` | Reads without MD tags on a chromosome of 48 million bases with long runs of N | DamageProfiler | `-i derived/jk2067.chr21.no_md.bam -r derived/chr21.fa` | `legacy` and the same | 1,479 | 10 | 10 |
| `hg00096-with-reference` | -r with a FASTA that holds one of the 86 sequences of the header (nf-core/eager issue 1127) | DamageProfiler | `-i data/hg00096-chr20/HG00096.chrom20.bam -r derived/chr20.fa` | `legacy` and the same | 2,924,253 | 10 | 10 |
| `hg00096-no-md` | 2.9 million reads without MD tags, with soft clips, insertions and deletions, against the FASTA | DamageProfiler | `-i derived/hg00096.no_md.bam -r derived/chr20.fa` | `legacy` and the same | 2,924,253 | 10 | 10 |
| `jk2067-downsampled-sam` | SAM text instead of BAM | DamageProfiler | `-i derived/jk2067_downsampled.sam` | `legacy` and the same | 12,473 | 10 | 10 |
| `jk2134-by-name` | Another order of the reads, which changes the order of the Java tool's hash maps (D-19) | DamageProfiler | `-i derived/jk2134.by_name.bam` | `legacy` and the same | 204,658 | 10 | 10 |
| `jk2782-cram` | CRAM 3.0 instead of BAM: no MD and NM tags, and seven of eight records unmapped | DamageProfiler | `-i derived/jk2782.v30.cram -r derived/Mammoth_MT_Krause.fasta` | `legacy` and the same | 1,197 | 10 | 10 |
| `jk2067-chr21-cram` | CRAM 3.0 against a chromosome with long runs of N | DamageProfiler | `-i derived/jk2067.chr21.v30.cram -r derived/chr21.fa` | `legacy` and the same | 1,479 | 10 | 10 |
| `hg00096-cram` | CRAM 3.0 of 2.9 million reads in 294 containers, with pairs, soft clips, insertions and deletions | DamageProfiler | `-i derived/hg00096.v30.cram -r derived/chr20.fa` | `legacy` and the same | 2,924,253 | 10 | 10 |
| `bwa-mem` | bwa mem: three quarters of the reads longer than 100 bases, hard clips, secondary alignments | DamageProfiler | `-i data/modern-bwa-mem/test.paired_end.sorted.bam` | `legacy` and the same | 5,642 | 10 | 10 |
| `bwa-mem-duplicates` | Flagged duplicates, which DamageProfiler 1.1 counts like other reads (D-08) | DamageProfiler | `-i data/modern-bwa-mem-duplicates/mitochon_standin.recalibrated.sorted.bam` | `legacy` and the same | 5,642 | 10 | 10 |
| `star-rna` | STAR: N operators for introns, soft clips, secondary alignments, no MD tags | DamageProfiler | `-i data/modern-star-rna/test.rna.paired_end.sorted.bam -r derived/chr22_40kb.fasta` | `legacy` and the same | 8,828 | 10 | 10 |
| `minimap2` | minimap2 with the short-read preset on a viral genome, no MD tags | DamageProfiler | `-i data/sarscov2-minimap2/test.paired_end.sorted.bam -r derived/sarscov2.fasta` | `legacy` and the same | 197 | 10 | 10 |
| `jk2782-mapdamage` | Mitochondrial capture without UDG treatment, merged pairs, MD tags and the FASTA file | mapDamage | `-i data/jk2782-mammoth-mt/JK2782.mapped.bam -r derived/Mammoth_MT_Krause.fasta --no-stats` | `profile -i data/jk2782-mammoth-mt/JK2782.mapped.bam -r derived/Mammoth_MT_Krause.fasta --emit mapdamage-2.2.3` | 1,197 | 5 | 5 |
| `jk2802-mapdamage` | Mitochondrial capture with full UDG treatment | mapDamage | `-i data/jk2802-mammoth-mt/JK2802.mapped.bam -r derived/Mammoth_MT_Krause.fasta --no-stats` | `profile -i data/jk2802-mammoth-mt/JK2802.mapped.bam -r derived/Mammoth_MT_Krause.fasta --emit mapdamage-2.2.3` | 1,544 | 5 | 5 |
| `jk2782-no-md-mapdamage` | Reads without MD tags: every reference base comes from the FASTA file | mapDamage | `-i derived/jk2782.no_md.bam -r derived/Mammoth_MT_Krause.fasta --no-stats` | `profile -i derived/jk2782.no_md.bam -r derived/Mammoth_MT_Krause.fasta --emit mapdamage-2.2.3` | 1,197 | 5 | 5 |
| `jk2782-min-baseq-mapdamage` | Bases below quality 20 left out: -Q 20 of mapDamage, --min-baseq 20 of this tool | mapDamage | `-i data/jk2782-mammoth-mt/JK2782.mapped.bam -r derived/Mammoth_MT_Krause.fasta -Q 20 --no-stats` | `profile -i data/jk2782-mammoth-mt/JK2782.mapped.bam -r derived/Mammoth_MT_Krause.fasta --min-baseq 20 --emit mapdamage-2.2.3` | 1,197 | 5 | 5 |
| `bwa-mem-mapdamage` | bwa mem: pairs, which have no length in lgdistribution.txt, hard clips, secondary alignments | mapDamage | `-i data/modern-bwa-mem/test.paired_end.sorted.bam -r derived/chr22_40kb.fasta --no-stats` | `profile -i data/modern-bwa-mem/test.paired_end.sorted.bam -r derived/chr22_40kb.fasta --emit mapdamage-2.2.3` | 5,640 | 5 | 5 |
| `bwa-mem-duplicates-mapdamage` | Flagged duplicates, which both leave out | mapDamage | `-i data/modern-bwa-mem-duplicates/mitochon_standin.recalibrated.sorted.bam -r derived/chr22_40kb.fasta --no-stats` | `profile -i data/modern-bwa-mem-duplicates/mitochon_standin.recalibrated.sorted.bam -r derived/chr22_40kb.fasta --emit mapdamage-2.2.3` | 3,984 | 5 | 5 |
| `minimap2-mapdamage` | minimap2 on a viral genome, no MD tags | mapDamage | `-i data/sarscov2-minimap2/test.paired_end.sorted.bam -r derived/sarscov2.fasta --no-stats` | `profile -i data/sarscov2-minimap2/test.paired_end.sorted.bam -r derived/sarscov2.fasta --emit mapdamage-2.2.3` | 197 | 5 | 5 |
| `jk2782-pmdtools` | PMDtools --deamination on a mammoth library without UDG | PMDtools | `--deamination < derived/jk2782.pmdtools.sam` | `profile -i derived/jk2782.pmdtools.sam --emit pmdtools-0.60` | 1,197 | 1 | 1 |
| `jk2782-pmdtools-udghalf` | --UDGhalf: C and G in CpG context, and at the first position of each end in any | PMDtools | `--deamination --UDGhalf < derived/jk2782.pmdtools.sam` | `profile -i derived/jk2782.pmdtools.sam --treatment half --emit pmdtools-0.60` | 1,197 | 1 | 1 |
| `jk2782-pmdtools-cpg` | --CpG: C and G in CpG context, which PMDtools takes from the read for a C | PMDtools | `--deamination --CpG < derived/jk2782.pmdtools.sam` | `profile -i derived/jk2782.pmdtools.sam --treatment full --emit pmdtools-0.60` | 1,197 | 1 | 0 |
| `jk2782-pmdtools-platypus` | --platypus: every pair of bases, in CpG context and outside it | PMDtools | `--platypus < derived/jk2782.pmdtools.sam` | `profile -i derived/jk2782.pmdtools.sam --emit pmdtools-0.60` | 1,197 | 1 | 1 |
| `jk2067-pmdtools` | --deamination on 125,285 reads of a library with full UDG, 2 of them with a deletion and an insertion or a clip | PMDtools | `--deamination < derived/jk2067.pmdtools.sam` | `profile -i derived/jk2067.pmdtools.sam --emit pmdtools-0.60` | 125,285 | 1 | 0 |
| `jk2067-pmdtools-udghalf` | --UDGhalf on the same reads, among them reads of 30 bases or fewer and reads with insertions and deletions | PMDtools | `--deamination --UDGhalf < derived/jk2067.pmdtools.sam` | `profile -i derived/jk2067.pmdtools.sam --treatment half --emit pmdtools-0.60` | 125,285 | 1 | 0 |
| `jk2067-pmdtools-platypus` | --platypus on the same reads | PMDtools | `--platypus < derived/jk2067.pmdtools.sam` | `profile -i derived/jk2067.pmdtools.sam --emit pmdtools-0.60` | 125,285 | 1 | 0 |
| `jk2067-plain-pmdtools-udghalf` | --UDGhalf on the reads of jk2067 of more than 30 bases with matches only | PMDtools | `--deamination --UDGhalf < derived/jk2067.pmdtools_plain.sam` | `profile -i derived/jk2067.pmdtools_plain.sam --treatment half --emit pmdtools-0.60` | 121,034 | 1 | 1 |
| `jk2067-plain-pmdtools-cpg` | --CpG on the same reads | PMDtools | `--deamination --CpG < derived/jk2067.pmdtools_plain.sam` | `profile -i derived/jk2067.pmdtools_plain.sam --treatment full --emit pmdtools-0.60` | 121,034 | 1 | 0 |
| `jk2067-plain-pmdtools-platypus` | --platypus on the same reads | PMDtools | `--platypus < derived/jk2067.pmdtools_plain.sam` | `profile -i derived/jk2067.pmdtools_plain.sam --emit pmdtools-0.60` | 121,034 | 1 | 1 |
| `jk2134-pmdtools` | --deamination on 204,658 reads on the mitochondrial genome with soft clips from circular realignment, 2 of them with a deletion and an insertion or a clip | PMDtools | `--deamination < derived/jk2134.pmdtools.sam` | `profile -i derived/jk2134.pmdtools.sam --emit pmdtools-0.60` | 204,658 | 1 | 0 |
| `jk2134-plain-pmdtools-udghalf` | --UDGhalf on the reads of jk2134-ena of more than 30 bases with matches only | PMDtools | `--deamination --UDGhalf < derived/jk2134.pmdtools_plain.sam` | `profile -i derived/jk2134.pmdtools_plain.sam --treatment half --emit pmdtools-0.60` | 201,983 | 1 | 1 |
| `jk2134-plain-pmdtools-cpg` | --CpG on the same reads | PMDtools | `--deamination --CpG < derived/jk2134.pmdtools_plain.sam` | `profile -i derived/jk2134.pmdtools_plain.sam --treatment full --emit pmdtools-0.60` | 201,983 | 1 | 0 |

## Inputs

| File | SHA-256 | Made by |
| --- | --- | --- |
| `data/chr22-40kb-reference/genome.fasta` | `48d0bbb875d37e529640d43f2751ec2a25e0ba1144f1994773e9c643d3cf9d05` | downloaded |
| `data/grch37-chr20/chr20.fa.gz` | `67a8ad2e59bd707a05d5addc964acc6f6c3813a71a4dc71afaedc102a9e123c1` | downloaded |
| `data/grch37-chr21/chr21.fa.gz` | `392e9acfdeb62a72a97fead0037362646958a78c59bdacf8448ee6481d8e479a` | downloaded |
| `data/hg00096-chr20/HG00096.chrom20.bam` | `56b2017d3817c22f9853464a977775bf1b73fcf9dfc374148ac0913a02347327` | downloaded |
| `data/jk2067-downsampled/JK2067_downsampled_s0.1.bam` | `65f68bde0128bcad5fe127463a391525eb245eb13d2d6e615df9ea4248cddd4a` | downloaded |
| `data/jk2067/JK2067.bam` | `03d25b27c269d6f86e0ce8b9866fe641cc46ce674dc0f67740af53f3a673735c` | downloaded |
| `data/jk2134-ena/JK2134.MT_realigned.rmdup.bam` | `b7cc09af3c14458bf51e0f3957590f0a522985b3c13716622998a728b6112a71` | downloaded |
| `data/jk2782-mammoth-mt/JK2782.mapped.bam` | `7bf408daf1d7c438af7829078f795d3838048c600903ac8d29662558bd8bf0eb` | downloaded |
| `data/jk2802-mammoth-mt/JK2802.mapped.bam` | `abe8b71ca9a2310807ca83ba3a50c6fd899b80a04c370ec892339b048bc67f92` | downloaded |
| `data/mammoth-mt-reference/Mammoth_MT_Krause.fasta` | `ad3bb60b81ea101578b63f9cc438fbff8e939374142492f779d6627d16d5d75e` | downloaded |
| `data/modern-bwa-mem-duplicates/mitochon_standin.recalibrated.sorted.bam` | `faef689e81749a98cecfb639788d24448f8ab36aefb82f42b7501267449fe48c` | downloaded |
| `data/modern-bwa-mem/test.paired_end.sorted.bam` | `1ab90e4d913e6078c5c5234322b3db4e0de1f5a09e923c21891b1f9e5a37cc77` | downloaded |
| `data/modern-star-rna/test.rna.paired_end.sorted.bam` | `65663815b591bf76118335606fc418a5e9434cb604ca12a6611c9b5f949d067c` | downloaded |
| `data/sarscov2-minimap2/test.paired_end.sorted.bam` | `2bebae3cb61c7cb900ef1afa58f6260887664501bc3cf38b4d1a73a9cf60b040` | downloaded |
| `data/sarscov2-reference/genome.fasta` | `1833c8720be7a62a4f132beefb68d2cbc32c3e20bd85a8939dba178850ba1ba4` | downloaded |
| `derived/Mammoth_MT_Krause.fasta` | `ad3bb60b81ea101578b63f9cc438fbff8e939374142492f779d6627d16d5d75e` | copying `data/mammoth-mt-reference/Mammoth_MT_Krause.fasta` |
| `derived/Mammoth_MT_Krause.fasta.fai` | `307bed380187918da3f9408dac11fb50d154f8cc18540529672ab2efd21e2fa2` | `samtools faidx derived/Mammoth_MT_Krause.fasta` |
| `derived/chr20.fa` | `492d104238f0268eec54a043075f059036226947de59293f872a7a50274fc137` | decompressing `data/grch37-chr20/chr20.fa.gz` |
| `derived/chr20.fa.fai` | `0675a4bea48c5ea5ced83b1a967b95b379f66047675e45c1613455e45753ab3b` | `samtools faidx derived/chr20.fa` |
| `derived/chr21.fa` | `976a8234c307ad42db13f624b6dd5a317d2367a57ea48cfdd81e614c6eef3380` | decompressing `data/grch37-chr21/chr21.fa.gz` |
| `derived/chr21.fa.fai` | `6a1459d36e16f87af708bb9ec3ca5f6aad33aae8c59b9f9d62e8ccf26e264871` | `samtools faidx derived/chr21.fa` |
| `derived/chr22_40kb.fasta` | `48d0bbb875d37e529640d43f2751ec2a25e0ba1144f1994773e9c643d3cf9d05` | copying `data/chr22-40kb-reference/genome.fasta` |
| `derived/chr22_40kb.fasta.fai` | `aa684078e5bc8ec77af619fb6c3e6e9e51e143d997d84ab213b47eff844757d1` | `samtools faidx derived/chr22_40kb.fasta` |
| `derived/sarscov2.fasta` | `1833c8720be7a62a4f132beefb68d2cbc32c3e20bd85a8939dba178850ba1ba4` | copying `data/sarscov2-reference/genome.fasta` |
| `derived/sarscov2.fasta.fai` | `7460341f2de1295e0b54f86ff8a39d33a4f3e11da8a2f3763194eeaad99694d4` | `samtools faidx derived/sarscov2.fasta` |
| `derived/jk2782.no_md.bam` | `56161190cc64bd42a059ae8ee458bee8c0c43ea26a6e7e3108bbb009b8f0180e` | `samtools view -b --no-PG -x MD -o derived/jk2782.no_md.bam data/jk2782-mammoth-mt/JK2782.mapped.bam` |
| `derived/jk2067.chr21.no_md.bam` | `cd3d0cca4e9eba76cf6f9ec28dce5c690548bc2545e035135c193217b834deab` | `samtools view -b --no-PG -x MD -e 'rname=="21"' -o derived/jk2067.chr21.no_md.bam data/jk2067/JK2067.bam` |
| `derived/hg00096.no_md.bam` | `c7820a63a043c0b4f67e062367019a13767899dfd5522b59e9aa10a18834e5f5` | `samtools view -b --no-PG -x MD -o derived/hg00096.no_md.bam data/hg00096-chr20/HG00096.chrom20.bam` |
| `derived/jk2134.by_name.bam` | `fdb6b09d44a0229dc72da279166a44d9ce78f8cfa8d6553c16394afa5ce42f98` | `samtools sort -n --no-PG -o derived/jk2134.by_name.bam data/jk2134-ena/JK2134.MT_realigned.rmdup.bam` |
| `derived/jk2067_downsampled.sam` | `54aec32f12651f81b8f6c5a751c4ec4bade769383ddf10d19d3ccf223fc7a3bb` | `samtools view -h --no-PG -o derived/jk2067_downsampled.sam data/jk2067-downsampled/JK2067_downsampled_s0.1.bam` |
| `derived/jk2782.v30.cram` | `f6aa0e1f177e4e5357ee506039c11c1695a6d3deffd4ab9d49e21b8cadcb04fc` | `samtools view -C --no-PG --output-fmt-option version=3.0 -T derived/Mammoth_MT_Krause.fasta -o derived/jk2782.v30.cram data/jk2782-mammoth-mt/JK2782.mapped.bam` |
| `derived/jk2067.chr21.v30.cram` | `b5e828ea63090016cad4d5354a083e83c5a28a96f9bd77ad4dc30127574beec1` | `samtools view -C --no-PG --output-fmt-option version=3.0 -T derived/chr21.fa -e 'rname=="21"' -o derived/jk2067.chr21.v30.cram data/jk2067/JK2067.bam` |
| `derived/hg00096.v30.cram` | `4f0ad929f04075d36df18094c60c96fc7103eb6cbf1ce5d92a82f28518281122` | `samtools view -C --no-PG --output-fmt-option version=3.0 -T derived/chr20.fa -o derived/hg00096.v30.cram data/hg00096-chr20/HG00096.chrom20.bam` |
| `derived/species_jk2067.txt` | `08a17d79f3b134d11cf1738c9c9d62c914d948acb4d199caf3cf0bd889bc8436` | copying `tests/differential/species_jk2067.txt` |
| `derived/jk2782.pmdtools.sam` | `fcea1de1df859ecfbb2597643ab1c82bedcb388f52cf5704f25db0e702cb4ec1` | `samtools view -h --no-PG -F 0xF04 -o derived/jk2782.pmdtools.sam data/jk2782-mammoth-mt/JK2782.mapped.bam` |
| `derived/jk2067.pmdtools.sam` | `10c788c812fe18180e8d26f7a16f86ac45c43d686bc4f473048d14426bd24f28` | `samtools view -h --no-PG -F 0xF04 -o derived/jk2067.pmdtools.sam data/jk2067/JK2067.bam` |
| `derived/jk2067.pmdtools_plain.sam` | `65afb163142f3554cce8a757af456e928ad71d753d0cd21004f1fa2e7a65fb66` | `samtools view -h --no-PG -F 0xF04 -e 'qlen > 30 && cigar =~ "^[0-9]+M$"' -o derived/jk2067.pmdtools_plain.sam data/jk2067/JK2067.bam` |
| `derived/jk2134.pmdtools.sam` | `85797f7fb7a12004b9b72ec1ebc8d743f9925bea09d2c69d264e3cad8438aea9` | `samtools view -h --no-PG -F 0xF04 -o derived/jk2134.pmdtools.sam data/jk2134-ena/JK2134.MT_realigned.rmdup.bam` |
| `derived/jk2134.pmdtools_plain.sam` | `552789e084f8d698aa1d50df6998703e74570501b23fe955f314564c7c0c5e7e` | `samtools view -h --no-PG -F 0xF04 -e 'qlen > 30 && cigar =~ "^[0-9]+M$"' -o derived/jk2134.pmdtools_plain.sam data/jk2134-ena/JK2134.MT_realigned.rmdup.bam` |
