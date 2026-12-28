# Credits

damageprofiler-rs is a reimplementation. The ideas, methods and file formats belong to the authors below. If you use this tool, cite the original tool whose function you used in addition to this project.

## Tools this project reimplements

| Tool | What is reimplemented | Version targeted | Licence | Reference |
| --- | --- | --- | --- | --- |
| [DamageProfiler](https://github.com/Integrative-Transcriptomics/DamageProfiler) | Command line, damage, length and edit-distance tables, `dmgprof.json` | 1.1 | GPL-3.0 | Neukamm J, Peltzer A, Nieselt K. DamageProfiler: fast damage pattern calculation for ancient DNA. *Bioinformatics* 37(20):3652-3653, 2021. doi:[10.1093/bioinformatics/btab190](https://doi.org/10.1093/bioinformatics/btab190) |
| [mapDamage2](https://github.com/ginolhac/mapDamage) | Misincorporation and composition tables, the length of a pair from its template length (master branch), the Bayesian damage model, base-quality rescaling | 2.2.3 | MIT | Jónsson H, Ginolhac A, Schubert M, Johnson PLF, Orlando L. mapDamage2.0: fast approximate Bayesian estimates of ancient DNA damage parameters. *Bioinformatics* 29(13):1682-1684, 2013. doi:[10.1093/bioinformatics/btt193](https://doi.org/10.1093/bioinformatics/btt193) |
| [PMDtools](https://github.com/pontussk/PMDtools) | The post-mortem damage score, damage tables by CpG context | 0.60 | GPL-3.0 | Skoglund P, Northoff BH, Shunkov MV, Derevianko AP, Pääbo S, Krause J, Jakobsson M. Separating endogenous ancient DNA from modern day contamination in a Siberian Neandertal. *PNAS* 111(6):2229-2234, 2014. doi:[10.1073/pnas.1318934111](https://doi.org/10.1073/pnas.1318934111) |
| [bamUtil](https://github.com/statgen/bamUtil) | Masking and soft-clipping the ends of reads, `trimBam` | 1.0.15 | GPL-3.0 | Jun G, Wing MK, Abecasis GR, Kang HM. An efficient and scalable analysis framework for variant extraction and refinement from population-scale DNA sequence data. *Genome Research* 25(6):918-925, 2015. doi:[10.1101/gr.176552.114](https://doi.org/10.1101/gr.176552.114) |
| [PyDamage](https://github.com/maxibor/pydamage) | The curve of the damage along the read for every reference, its likelihood-ratio test and q-values; not its predicted accuracy | 1.0 | GPL-3.0 | Borry M, Hübner A, Rohrlach AB, Warinner C. PyDamage: automated ancient damage identification and estimation for contigs in ancient DNA de novo assembly. *PeerJ* 9:e11845, 2021. doi:[10.7717/peerj.11845](https://doi.org/10.7717/peerj.11845) |

The damage model used by mapDamage2 goes back to Briggs AW et al. Patterns of damage in genomic DNA sequences from a Neandertal. *PNAS* 104(37):14616-14621, 2007. doi:[10.1073/pnas.0704665104](https://doi.org/10.1073/pnas.0704665104)

## Tools whose methods are planned for later milestones

These are named here so the credit exists before the code does. Each entry gets its full citation and the version compared against when the feature is implemented.

| Tool | Planned use |
| --- | --- |
| [metaDMG](https://github.com/metaDMG-dev/metaDMG-cpp) | Beta-binomial damage fit. Version 0.5.4 was run for comparison (M5-06) |
| [ngsBriggs](https://github.com/RAHenriksen/ngsBriggs) | Maximum-likelihood estimation of the Briggs parameters. Commit `a1239ff` was run for comparison (M5-06) |
| [pmd-mask](https://github.com/MaelLefeuvre/pmd-mask) | Masking up to a frequency threshold, and only of bases that damage can have changed: the ideas are in `trim`. Version 0.3.2 was read, and run for comparison (M6-06) |

## Libraries

| Library | Role | Licence |
| --- | --- | --- |
| [noodles](https://github.com/zaeleus/noodles) by Michael Macias and contributors | Reads SAM, BAM, CRAM, BGZF and indexed FASTA | MIT |
| [crossbeam-channel](https://github.com/crossbeam-rs/crossbeam) by the Crossbeam project developers | Passes batches of records from the reading thread to the counting threads | MIT or Apache-2.0 |
| [serde_json](https://github.com/serde-rs/json) by David Tolnay, Erick Tryzelaar and contributors | Writes `damageprofiler-rs.json` | MIT or Apache-2.0 |
| SipHash by Jean-Philippe Aumasson and Daniel J. Bernstein | Not a dependency. `profile --subsample` chooses reads by SipHash-2-4 of their names, implemented in `crates/damageprofiler-core/src/sampling.rs` from the paper and checked against its test values. Aumasson J-P, Bernstein DJ. SipHash: a fast short-input PRF. *INDOCRYPT 2012*, LNCS 7668:489-508. doi:[10.1007/978-3-642-34931-7_28](https://doi.org/10.1007/978-3-642-34931-7_28) | Own code; the reference implementation is CC0-1.0 |
| [htsjdk](https://github.com/samtools/htsjdk) by the Broad Institute and contributors | Not a dependency. DamageProfiler 1.1 takes its reference bases from htsjdk 2.22.0, so the rules of `SequenceUtil.makeReferenceFromAlignment` and `SequenceUtil.calculateMdAndNmTags` are reimplemented in `crates/damageprofiler-core/src/md.rs` to give the same numbers | MIT |
| [Apache Commons Math](https://commons.apache.org/proper/commons-math/) by the Apache Software Foundation | Not a dependency. DamageProfiler 1.1 computes its summary statistics with commons-math3 3.5, so the formulas of its `Mean`, `Variance` and `Percentile` classes are reimplemented in `crates/damageprofiler-core/src/statistics.rs` to give the same numbers | Apache-2.0 |
| Adobe Core 14 font metrics by Adobe Systems | Not a dependency. The advance widths of Helvetica and Helvetica-Bold for the printable ASCII characters are in `crates/damageprofiler-core/src/plot/pdf.rs`, with Adobe's copyright notice, to place the text of the plots; PDF readers draw the text in their own copy of these standard fonts | Adobe's terms for the Core 14 AFM files |
| [Gson](https://github.com/google/gson) by Google and contributors | Not a dependency. DamageProfiler 1.1 writes `dmgprof.json` with Gson 2.2.2, so its pretty-printed layout and string escaping are reproduced in `crates/damageprofiler-core/src/legacy.rs` | Apache-2.0 |
| [pmdshodh](https://github.com/dpatel511/pmdshodh) 0.4.2 by its contributors | Not a dependency. The check of the kind of library that the damage shows, in `crates/damageprofiler-core/src/pattern.rs`, takes over the sites, rules and cutoffs of pmdshodh's mode check, which were set on real libraries, and its tests use the rates of real libraries that pmdshodh's tests list | MIT |
| [R](https://www.r-project.org/) by the R Core Team | Not a dependency. mapDamage 2.2.3 writes its frequency files with R's `write.table`, so the way R 4.4.2 chooses the digits of a number, in `scientific` and `formatReal` of `src/main/format.c`, is reimplemented in `crates/damageprofiler-core/src/r_format.rs` to give the same text | GPL-2.0-or-later |
| R's smoothing spline, `sbart.c` and `sgram.f` of its package stats, after code by Finbarr O'Sullivan, and the package [gam](https://cran.r-project.org/package=gam) by Trevor Hastie, which calls its copy of them | Not a dependency. mapDamage 2.2.3 smooths its nick frequencies with gam, so the search for the smoothing parameter in R's code is reimplemented in `crates/damageprofiler-core/src/briggs/smoother.rs`, with the settings that gam gives it, to give the same numbers | R: GPL-2.0-or-later; gam: GPL-2 |
| [libm](https://github.com/rust-lang/compiler-builtins) by the Rust project developers, after musl | Logarithms, exponentials and the gamma function of the damage model, the same on every platform | MIT |

## Tools used for testing and benchmarking

The benchmark runs the original tools named above and [bam2prof](https://github.com/grenaud/bam2prof) 1.1.3 (Renaud G and others, GPL-3.0, doi:[10.1093/bioinformatics/btaf407](https://doi.org/10.1093/bioinformatics/btaf407)). [Bioconda](https://bioconda.github.io) and [conda-forge](https://conda-forge.org) package most of them, and [pixi](https://pixi.sh) installs them. Its inputs are made with [AdapterRemoval](https://github.com/MikkelSchubert/adapterremoval), [bwa](https://github.com/lh3/bwa), [bowtie2](https://github.com/BenLangmead/bowtie2), [minimap2](https://github.com/lh3/minimap2), [Picard](https://broadinstitute.github.io/picard/), [samtools](https://www.htslib.org) and the [SRA Toolkit](https://github.com/ncbi/sra-tools). None of them is redistributed.

[gargammel](https://github.com/grenaud/gargammel) for simulated data with known damage, and its `mapDamage2prof` and `deamSim`, which read the `misincorporation.txt` of mapDamage and of this tool in the tests of `--emit mapdamage-2.2.3` (Renaud G, Hanghøj K, Willerslev E, Orlando L. gargammel: a sequence simulator for ancient DNA. *Bioinformatics* 33(4):577-579, 2017. doi:10.1093/bioinformatics/btw670); [bam2prof](https://github.com/grenaud/bam2prof) and [pmdshodh](https://github.com/dpatel511/pmdshodh) as benchmark comparisons, and pmdshodh's `damage` command, whose mode check the check of the kind of library is held against; the Java runtime and JavaFX in the pinned DamageProfiler container, to record what `Color.web` makes of the values of the colour options; [MultiQC](https://github.com/MultiQC/MultiQC) for downstream compatibility checks: it reads the output of DamageProfiler 1.1 and of this tool in `cargo xtask differential`; [samtools](https://github.com/samtools/samtools) to build test inputs from the downloaded files, to write the CRAM test files and the indexes, and to say which reads overlap a region, which the tests of `--regions` are held against, and its `calmd` to give the reads the tags of a masked reference; [bedtools](https://github.com/arq5x/bedtools2) `maskfasta` to mask a reference at the positions of a BED file, as nf-core/eager does, which the tests of `--mask-bed` are held against (Quinlan AR, Hall IM. BEDTools: a flexible suite of utilities for comparing genomic features. *Bioinformatics* 26(6):841-842, 2010. doi:10.1093/bioinformatics/btq033); [Picard](https://github.com/broadinstitute/picard), scramble of [io_lib](https://github.com/jkbonfield/io_lib) and [cramtools](https://github.com/enasequence/cramtools) to write CRAM test files as other programs write them.

## Data

The tests and benchmarks use published data. Nothing is redistributed; [data/datasets.toml](data/datasets.toml) points to the original archives. The people who produced the data are credited here.

| Data | Used as | Source |
| --- | --- | --- |
| Cave bear TU7 | Benchmark | Gretzinger J et al. Large-scale mitogenomic analysis of the phylogeography of the Late Pleistocene cave bear. *Sci. Rep.* 9:10700, 2019. ENA PRJNA545596 |
| Egyptian mummy JK2134 | Tests, benchmark, mapper comparison | Schuenemann VJ et al. Ancient Egyptian mummy genomes suggest an increase of Sub-Saharan African ancestry in post-Roman periods. *Nat. Commun.* 8:15694, 2017. ENA PRJEB15464 |
| Jorgen533 | Benchmark, UDG comparison | Schuenemann VJ et al. Ancient genomes reveal a high diversity of Mycobacterium leprae in medieval Europe. *PLoS Pathog.* 14:e1006997, 2018. ENA PRJEB19769 |
| Motala12, Loschbour | Benchmark | Lazaridis I et al. Ancient human genomes suggest three ancestral populations for present-day Europeans. *Nature* 513:409-413, 2014. ENA PRJEB6272 |
| Dental calculus B61 | Per-reference profiles | Warinner C et al. Pathogens and host immunity in the ancient human oral cavity. *Nat. Genet.* 46:336-344, 2014. ENA PRJNA216965 |
| Post6 | UDG-half libraries, two-colour chemistry | Andrades Valtueña A et al. The Stone Age Plague and Its Persistence in Eurasia. *Curr. Biol.* 27(23):3683-3691, 2017. ENA PRJEB19335 |
| Barley TU1117 | Large plant genome | ENA study PRJEB72849, Ancient DNA sequences from desiccated barley grains from desert regions in Israel |
| Tumat wolf | A platform other than Illumina | Mak SST et al. Comparative performance of the BGISEQ-500 vs Illumina HiSeq2500 sequencing platforms for palaeogenomic sequencing. *GigaScience* 6(8):1-13, 2017. ENA PRJEB21089 |
| Early medieval individual I20653 | Single-stranded library | Gretzinger J et al. The Anglo-Saxon migration and the formation of the early English gene pool. *Nature* 610:112-119, 2022. ENA PRJEB54899 |
| JK2067, JK2782, JK2802 | Tests | [nf-core/test-datasets](https://github.com/nf-core/test-datasets), branch `eager`, maintained by the nf-core/eager developers |
| HG00096 | Modern sample without damage | The 1000 Genomes Project, phase 3 |
| Modern human reads on chromosome 22 from bwa mem and STAR, SARS-CoV-2 reads from minimap2, and their references | Tests: what other mappers write | [nf-core/test-datasets](https://github.com/nf-core/test-datasets), branch `modules`, maintained by the nf-core community |
| GRCh37 chromosomes | Reference | Ensembl |
| GRCh37 with decoy sequences (hs37d5) | Reference | The 1000 Genomes Project, phase 2 |
| Barley Morex V3, dog CanFam3.1, and the genomes of the bacteria and mitochondria | Reference | NCBI Assembly and Nucleotide; accessions in `data/datasets.toml` |

The barley grain is cited by the title of its archive study, because no publication that names it was found. The choice of datasets for library types follows the benchmark sample sheets of [nf-core/eager](https://github.com/nf-core/eager).

## Guidance

The project follows the principles at [rewrites.bio](https://rewrites.bio/).
