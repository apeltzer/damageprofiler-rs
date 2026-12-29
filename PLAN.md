# damageprofiler-rs: project plan

Status: **approved 2026-12-18**. Milestone M0 is complete except for the part of M0-06 that concerns mapDamage's statistics and rescaling and the library modes of PMDtools' score; those findings are verified at the start of M5 and M6. The library modes of PMDtools' `--deamination` were verified in M4-04.

This is the single plan for the project. Section 13 holds the milestones and issues as checkboxes, section 14 the open points that need a decision before implementation starts. The facts about the reference tools that this plan relies on are recorded in [docs/research/reference-tools.md](docs/research/reference-tools.md).

## 1. Goal

A Rust tool that

1. replaces the unmaintained Java [DamageProfiler](https://github.com/Integrative-Transcriptomics/DamageProfiler) (latest release 1.1, 2020) as a drop-in: same command line, same output files, same numbers, existing MultiQC module and nf-core module work unchanged;
2. is much faster and uses bounded memory, whatever the size of the BAM or the reference;
3. also covers what mapDamage2 and PMDtools offer and DamageProfiler lacks: flanking base composition, damage model estimation, base-quality rescaling, PMD scores and filtering, CpG and UDG-aware counting, real single-stranded library support;
4. closes the damage-related requests in nf-core/eager (section 4);
5. is validated against every tool it claims to replace, and benchmarked against all of them, with the evidence in this repository.

### Non-goals

- Taxonomic assignment or LCA (ngsLCA, metaDMG `lca`, MaltExtract), read mapping, read simulation.
- Methylation inference, genotyping, mitochondrial consensus calling.
- The full AuthentiCT HMM, reference-free clustering, source tracking.
- A desktop GUI. The Java GUI is replaced by a self-contained HTML report (open point OP-12).
- Pixel-identical plots. Plot files keep their names and content, not their rendering.

## 2. Principles

The plan follows [rewrites.bio](https://rewrites.bio/). How each principle is applied here:

| Principle | Applied as |
| --- | --- |
| Credit the original authors | `CREDITS.md` and README cite DamageProfiler, mapDamage2, PMDtools and every tool whose method is reimplemented, with DOIs and versions. `CITATION.cff` asks users to cite the originals too. |
| Emulate exactly | A compatibility mode per reference tool. Deterministic text outputs are byte-identical; floating-point and stochastic outputs meet tolerances defined in section 6 and approved by you (OP-11). |
| Be transparent about AI | README states which AI tools were used and for what, how correctness was verified, and where validation is thin. |
| Think big | One pass over the alignment file feeds one count structure from which every output is derived; profile, score, rescale and trim can share that pass. aarch64 is a first-class target. |
| Work small | Every issue is validated against the original before the next one starts. Milestone 1 is drop-in parity only. |
| Test and benchmark with real data | Section 10 and 11. Synthetic data is used for iteration and for ground truth, never as the only validation. |
| Build only what you need | Features ship in tiers. Anything not implemented fails with a clear error that names the original tool. No flag is silently ignored. |
| Pin versions and document | Each equivalence claim names the exact version, container digest, command line, dataset and date, in the repository. |
| Maintain and govern | `CONTRIBUTING.md`, `CHANGELOG.md`, tagged releases, a written policy for upstream version changes. |
| Preserve compatibility | Same file names, headers, column order and summary statistics in compatibility mode. |
| Contribute upstream responsibly | Suspected upstream bugs are reproduced by hand with the original tool on clean data before anyone files them. Nothing is filed automatically. |

There is a tension between "build only what you need" and the request for a superset of three tools. The plan resolves it by staging: each tier ships only when it has been validated against its reference tool, and features without a reference tool to validate against are labelled experimental.

## 3. What the scouting found

Details and sources are in [docs/research/reference-tools.md](docs/research/reference-tools.md). The findings that shape the plan:

### DamageProfiler 1.1 (Java)

- It is single-threaded, keeps one value per read in memory (the cause of the heap crashes), loads the whole FASTA whenever `-r` is given, and re-reads the BAM once per species in `-s`/`-sf` mode.
- The released 1.1 jar contains bugs that change output: `editDistance.txt` counts are always 0, `misincorporation.txt` lacks a tab in three of four blocks, the summary statistics that MultiQC shows are off by one count per length, `-l` is reset to 100 after the first read, `->T` insertions are never counted, deletions are never counted.
- It only filters unmapped reads. Duplicates, secondary and supplementary alignments are counted.
- Positions are read coordinates including soft-clipped bases, which differs from mapDamage.
- `-sslib` changes only the line width in a plot.
- These findings come from reading the source and from two real output directories. Nothing was run, so each one is re-verified at runtime in M0 before the plan treats it as fact.

### mapDamage2

- Two diverging lines exist: release 2.2.3 (per-reference tables, `5pCtoT_freq.txt`) and unreleased master (per-library tables, no freq files, no tests).
- The Bayesian model is small (24 data rows, about 30 lines of likelihood). Its MCMC is unseeded, so mapDamage does not reproduce its own output; bit-identity is not a meaningful target there.
- Rescaling is a simple, fully specified per-base formula on top of the fitted correction table.

### PMDtools 0.60

- The score is a closed-form log-likelihood ratio; no fitting is involved.
- Several options are broken upstream (`--adjustbaseq`, `--maskterminaldeaminations`, `--first` in the tagged release, `--noCpG`).
- A Rust reimplementation already exists: `pmdshodh` (MIT, alpha, nf-core module, eager PR #1233). See OP-06.

### nf-core/eager

- The complaints are about speed, memory and robustness of DamageProfiler, not about missing metagenomic features.
- The drop-in contract is small: a binary accepting `-i -o -r -sf`, the known output directory, and `dmgprof.json` with seven keys.
- Open requests a damage tool could close: #989 (PMD-style estimation tables), #1101 (edit distance), #181 (CRAM), #371 (deamination-based contamination, partly), #1087 (masking).
- eager 2.x pins DamageProfiler 0.4.9, which has a different command line and output layout from 1.1.

### Other tools

- No Rust rewrite of DamageProfiler or mapDamage exists.
- `bam2prof` (C++) is the fastest existing profiler and belongs in the benchmark.
- PyDamage, metaDMG and ngsBriggs contribute the model-fitting features worth absorbing; gargammel provides simulated data with known damage.

## 4. Scope

Tier decides the order, not whether a feature is wanted. "Reference" is the tool the feature is validated against.

### Tier 1: drop-in replacement (milestones M1 to M3)

| Feature | Reference | eager issue |
| --- | --- | --- |
| DamageProfiler 1.1 command line and all text outputs, including `dmgprof.json` | DamageProfiler 1.1 | |
| SAM, BAM, CRAM 3.0/3.1 input, stdin, format detected by content | | #181 |
| Reference from MD tags, FASTA only where needed, never loaded whole | DamageProfiler 1.1 | #173 |
| Memory independent of read count | | #545, #942 |
| Multithreaded decoding, identical output for any thread count | | |
| Read cap and seeded subsampling | mapDamage `-n` | #1020 |
| Valid zero-filled output on empty input, honest exit codes | | #171, #434, #543 |
| Header and FASTA consistency checks with clear errors | | #1125, #1127 |
| All references in one pass (`-s`, `-sf`), per-reference and per-library strata | DamageProfiler 1.1 | #468 |
| Damage, length and edit-distance plots with fixed-axis options; HTML report | DamageProfiler 1.1 | #336, #1147 |

### Tier 2: mapDamage2 and PMDtools counting features (M4)

| Feature | Reference | eager issue |
| --- | --- | --- |
| Read filters: flags, MAPQ, base quality, length | mapDamage, PMDtools | |
| `misincorporation.txt`, `dnacomp.txt` with reference flanks, `lgdistribution.txt`, freq files in mapDamage format | mapDamage 2.2.3 | |
| Library type and UDG treatment that change the numbers, not the plot | PMDtools, mapDamage | #512, #805 |
| CpG and non-CpG tables (`--deamination`, `--platypus`, `--first`) | PMDtools 0.60 | #349, #989 |
| Edit distance and percent identity per stratum | | #1101 |
| Unmerged paired-end reads: fragment ends and insert sizes | mapDamage master | #1279 |
| Positions masked from a BED file | bedtools + PMDtools | #844, #1029 |
| Check of observed pattern against declared library type | pmdshodh | |

### Tier 3: models and read-level operations (M5, M6)

| Feature | Reference | eager issue |
| --- | --- | --- |
| Briggs model fit, deterministic, plus seeded MCMC with mapDamage-style output | mapDamage 2.2.3, ngsBriggs | |
| Exponential-decay fit per stratum with likelihood-ratio test and q-values | PyDamage, metaDMG `dfit` | |
| Base-quality rescaling | mapDamage 2.2.3 | #583, #933 |
| PMD score as tag, table or filter, without `samtools calmd` | PMDtools 0.60, pmdshodh | #36, #324, #567 |
| End trimming, soft-clipping and masking, including frequency-threshold masking | bamUtil trimBam, pmd-mask | #27, #612, #805 |

### Backlog (after 1.0)

Per-taxon aggregation from an accession-to-taxid map or an existing `.lca` file (metaDMG, bamdam); per-read ancient posterior using damage and length (ngsBriggs); damage at one end conditional on the other, and a quick terminal C>T contamination estimate (schmutzi, AuthentiCT `-t`); mismatch rate by read length (AMBER); SNP-catalogue-aware masking (bamRefine, #1087); sequence complexity per reference (bamdam); matrix export for clustering (AdDeam).

## 5. Compatibility targets

| Target | Version | Mode name | Notes |
| --- | --- | --- | --- |
| DamageProfiler | 1.1 jar, sha256 `009a5d6a…`, on OpenJDK 11.0.9.1 as shipped in `quay.io/biocontainers/damageprofiler:1.1--hdfd78af_2` | `dp-1.1` | The git tag `v1.1` does not point at the 1.1 code; the jar is the target. Java number formatting changed in JDK 19; the target is the older algorithm, which does not always print the shortest round-trip digits and has to be emulated as such. |
| mapDamage | 2.2.3 | `mapdamage-2.2.3` | Master's per-library split is offered as a native feature, not as a compatibility target (OP-05). |
| PMDtools | 0.60 | `pmdtools-0.60` | Tag and master differ in whitespace and in one crash; one of them has to be chosen (OP-06). |

DamageProfiler 0.4.9 is a benchmark competitor only, not a compatibility target (OP-03).

## 6. What "equivalent" means

| Output class | Requirement in compatibility mode |
| --- | --- |
| Integer count tables | Byte-identical |
| Frequency tables and JSON numbers | Byte-identical, which requires reproducing Java's `Double.toString`, `%.6f` rounding and `BigDecimal.toPlainString`. Any value that cannot be matched is listed in the validation report and must be within one unit in the last printed digit. |
| `dmgprof.json` | Same keys and values. Byte-identity is the aim; Java's hash-map key order for the length tables may limit it to semantic equality. |
| Log file, plots, PDFs | Excluded from the byte comparison. Plot files have the same names, compared in the differential runs; what they show is tested against the tables of the same run. No log file. |
| PMD scores | Equal at the three decimals written to the `DS` tag. Rounding ties caused by `pow` and `ln` differences are counted and reported. |
| Rescaled BAM | Identical sequence, quality strings and `MR` tags given the same correction table. |
| MCMC posterior summaries | Posterior means within Monte Carlo error of the mean over repeated mapDamage runs. mapDamage is unseeded, so a single run is not a fixed reference. |
| Model fits | Parameter recovery on simulated data with known parameters, plus agreement with the reference tool within stated tolerances. |

The tolerances for the last three rows are proposals until you approve them (OP-11).

### Deviations register

Every place where native behaviour differs from an original is recorded in [docs/deviations.md](docs/deviations.md) with an identifier, an input that shows it, and the mode that restores the original behaviour. The register started in this section with D-01 to D-13 and moved to that file with M1-08. Identifiers are never reused.

## 7. Interfaces

### Command line

Proposed commands. Flag names are settled in issue M1-07 and M1-08; the Java flags are fixed by compatibility.

| Command | Purpose | Tier |
| --- | --- | --- |
| `damageprofiler-rs profile` | One pass: substitution counts, lengths, edit distance, composition, per stratum; tables, JSON, plots, report | 1, 2 |
| `damageprofiler-rs legacy` | The Java 1.1 command line, flag for flag. Also selected automatically when the binary is invoked as `damageprofiler` | 1 |
| `damageprofiler-rs report` | Re-render plots and HTML from a results JSON | 1 |
| `damageprofiler-rs fit` | Estimate damage model parameters from a results JSON, as built in M5-02 ([decision record](docs/decisions/0027-maximum-likelihood.md)); from mapDamage tables or an alignment file, not yet | 3 |
| `damageprofiler-rs score` | PMD score per read: table, `DS` tag, or threshold filter, as built in M6-02 ([decision record](docs/decisions/0034-pmd-score.md)) | 3 |
| `damageprofiler-rs rescale` | Rescale base qualities from a fitted correction table, as built in M6-03 ([decision record](docs/decisions/0035-rescale.md)) | 3 |
| `damageprofiler-rs trim` | Mask or soft-clip read ends, as built in M6-04 ([decision record](docs/decisions/0036-trim.md)) | 3 |

Options shared by all commands that read alignments:

| Group | Options |
| --- | --- |
| Input | `-i/--input <FILE or ->`, `-r/--reference <FASTA>`, `--format auto,sam,bam,cram`, `-@/--threads` |
| Selection | `--regions <BED>`, `--references <NAME,...>`, `--references-file <FILE>`, `--mask-bed <BED>` |
| Read filters | `--min-mapq`, `--min-baseq`, `--min-length`, `--max-length`, `--exclude-flags`, `--require-flags`, `--only-merged` |
| Sampling | `--max-reads`, `--subsample <FRACTION>`, `--seed` |
| Library | `--library ds,ss`, `--treatment none,half,full` |

Options specific to `profile`:

| Group | Options |
| --- | --- |
| Counting | `--window` (positions per end), `--around` (flanking reference bases), `--by reference,sample,library,read-group`, `--min-reads-per-stratum` |
| Output | `-o/--outdir`, `--emit dp-1.1,mapdamage-2.2.3,pmdtools-0.60` (repeatable), `--no-plots`, `--no-report`, `--plot-positions`, `--ymax`, `--title` |
| Scores in the same pass | `--score-output`, `--score-table`, `--score-output-format`, `--score-threshold`, `--score-upper-threshold`, `--score-no-tag`, as built in M6-05 ([decision record](docs/decisions/0037-one-pass.md)) |

`legacy` accepts exactly the Java 1.1 flags: `-i -o -r -t -s -sf -l -title -yaxis_dp_max -color_c_t -color_g_a -color_insertions -color_deletions -color_other -only_merged -sslib -h -v`. The Java flags are single-dash with multi-character names, which a standard Rust argument parser does not accept, so `legacy` reads its arguments itself. Running with no arguments, which starts the Java GUI, prints an error that points to the original tool.

As built in M1-07:

- `-t` takes 1 to 100 and `-l` only 100, the values with which the Java tool finishes (D-04).
- `-title`, `-yaxis_dp_max` and the five colour options are accepted and reported as without effect until the plots exist (M3). Changed with M3-03, below.
- `-sf` wins over `-s`; the lines of the file are trimmed and empty lines left out; a name is matched against the whole reference name; each name gets `<o>/<name>/`. A name must be a plain relative path, since it becomes a directory.
- `-v` prints `damageprofiler-rs <version> (legacy mode: command line and output of DamageProfiler v1.1)`. `dmgprof.json` still names DamageProfiler 1.1, as the files have to equal the Java tool's.
- Exit codes are this tool's (below), not the Java tool's, which exits 0 on a missing input file and 1 on most else.
- `--threads <N>` is accepted as a second option that the Java tool does not have, next to `--compat` (M2-01).
- Every run prints one line on standard error that names the mode and the reproduced or corrected deviations. Nothing but errors goes to standard output or into the output folder besides the ten files and, from M3-03, the eight plot files, and from M3-06 the summary of several species: no `DamageProfiler.log`.
- `--compat fixed` (OP-02, built in M1-08) corrects the defects of the Java tool's writers and nothing else: D-01, D-02, D-03 and D-19. What is counted stays as the Java tool counts it, so the seven other files are identical. `dmgprof.json` keeps its metadata, `tool_name` DamageProfiler and `version` 1.1, so that the layout is exactly the Java tool's; whether a corrected file should say so in its metadata is open.
- Added with M3-03 ([decision record](docs/decisions/0011-legacy-plots.md)): the eight plot files of DamageProfiler 1.1 under its names, three PDF and five SVG, in every folder that gets tables. They show the numbers of the tables of the same run, drawn in the style of `profile`'s plots, with every 3' curve the right way round (D-13) and the edit distances of the reads where `editDistance.txt` has zeros (D-01). `-title` sets the title (the input's file name without extension unless given), `-yaxis_dp_max` the top of the frequency axis (0.4 unless given, 0 fits it to the data), `-sslib` draws `G>A` thin, and the five colour options take hexadecimal codes and the colour names of CSS; other colour forms and a `-yaxis_dp_max` below 0 are errors with exit code 1. The PDF writer is own code. The summary PDF of several species follows with M3-06.
- Added with M3-06 ([decision record](docs/decisions/0014-legacy-summary.md)): with `-s` or `-sf` and more than one name, `<input>_summary.pdf` beside the folders, under the Java tool's name and in the same cases. It begins with an overview table of the names in the order of the list: reads used, their share of all records, `C>T` at the first base of the 5' end and `G>A` at the last base of the 3' end. Then each name has a page with the plots of its folder: 5' and 3' damage, edit distances and lengths. Pages are 1440 by 920 points. A name without reads gets a page with its own empty plots, and a name given twice gets one page.

`profile` as built in M1-08:

- Options: `-i`, `-o`, `-r` and `--window` (25 unless given). The other options of the tables above arrive with their issues; until then they are unknown options and an error.
- Files: `damageprofiler-rs.json`, `counts.tsv`, `frequencies.tsv`, `lengths.tsv`, `edit_distance.tsv` and `composition.tsv`, described in [docs/profile-output.md](docs/profile-output.md). Every table has the `stratum` column of the layout below, with the one value `all` until M2-03. The JSON file has format version 0.1 until M3-01 publishes its schema.
- Added with M2-03: `--by` with the keys `reference`, `sample`, `library` and `read-group`, and `--min-reads-per-stratum` (1 unless given). Several keys give a group per combination of values that has a read. A stratum is named by its values joined with `;`, `*` for a value that is not known and `%` escapes for the few characters that would break a name; `all` comes first. A seventh file, `strata.tsv`, lists every group with its reads, also those too small for the tables. Strata come in the order of the header.
- Added with M2-04 ([decision record](docs/decisions/0004-sampling.md)): `--subsample FRACTION` with `--seed` (0 unless given), and `--max-reads N`. A record belongs to the share if SipHash-2-4 of its read name under the seed is below the fraction, so the choice depends on nothing but name and seed: not on threads, order, format or platform, and the reads of a pair go together. Records outside the share are not decoded. `--max-reads` counts the first `N` reads of the input and reads no further; it is a cap, not a random choice of `N` reads as `mapDamage -n N` makes one, which would need `N` reads in memory or a second pass. `legacy` has neither option: it has the command line of the Java tool.
- Added with M2-06 ([decision record](docs/decisions/0006-places.md)): `--references NAME,...`, `--references-file FILE` and `--regions BED`, and `--no-index`. A read is chosen by where it is aligned, as `samtools view -L` chooses: its alignment and a region share a position, deleted and skipped positions among them, and a read without an alignment is at its one position. Reads elsewhere are in no number of the output, so the files do not depend on how the reads were found. An index next to a BAM or CRAM file (`.csi`, `.bai`, `.crai`) has only the parts of the file read that it names; the files are the same with it and without it. `legacy` has none of these options: it has the command line of the Java tool.
- Changed with M3-01 ([decision record](docs/decisions/0009-summary-file.md)): `damageprofiler-rs.json` has format version 1.0 and holds, for all reads and each group, the numbers of `counts.tsv`, `lengths.tsv`, `edit_distance.tsv` and `composition.tsv`, so that `report` and `fit` can read it alone. The JSON Schema `schema/damageprofiler-rs-1.0.schema.json` describes it and refuses every key it does not describe; a key added raises the second number of the version, anything else the first.
- Added with M3-02 ([decision record](docs/decisions/0010-plots.md)): `plots/damage.svg`, `plots/lengths.svg` and `plots/edit_distance.svg`, of all reads, and the options `--no-plots`, `--plot-positions` (25, or the window if it is smaller), `--ymax` and `--title` (the input's file name unless given). The damage plot shows both ends side by side on one scale, the 3' end mirrored, `C>T` red and `G>A` blue as in DamageProfiler 1.1, the other substitutions grey; insertions and deletions are not drawn. The frequency axis fits the data unless `--ymax` is given. The groups of `--by` are not plotted; the report of M3-04 shows them.
- Added with M3-04 ([decision record](docs/decisions/0012-report.md)): `report.html`, one file that loads nothing, with the reads used, the `C>T` and `G>A` frequencies at the first base of each end, the median and mean length and the three plots of all reads; with `--by`, a table of the groups that can be sorted and filtered, and the same numbers and plots of each group, shown in place of those of all reads by a short script and named in the address as `#view-N`. The plots of the 100 groups with the most reads are part of the page, and the 1,000 with the most reads are listed; `strata.tsv` lists all. The plot options draw the report's plots too; `--no-report` leaves the report out, and `--no-plots` with a plot option is an error only together with `--no-report`.
- Added with M4-01 ([decision record](docs/decisions/0016-read-filters.md)): the read filters of the table above, for `profile`; `legacy` keeps the options of the Java tool. `--exclude-flags` and `--require-flags` take a number or names as samtools does, and `--exclude-flags` replaces the default of OP-08; unmapped reads are always left out. `--min-mapq` keeps reads without a mapping quality (255), `--only-merged` keeps the names `M_` and `MT_` of AdapterRemoval, and `--min-length`/`--max-length` act on the molecule length. `--min-baseq` takes a read base of a lower quality and the reference base under it out of the counts, as mapDamage does, and leaves out reads without qualities. A read left out is counted under the first reason that applies. A filter no read can pass is a usage error. The summary file has format 1.1 with the settings and the reasons; `report` reads 1.0 and 1.1.
- Added with M4-02 ([decision record](docs/decisions/0017-mapdamage-tables.md)): `--emit mapdamage-2.2.3` writes `misincorporation.txt`, `lgdistribution.txt`, `5pCtoT_freq.txt` and `3pGtoA_freq.txt` of mapDamage 2.2.3 into `compat/mapdamage/results_<input>/` (`results_stdin` for `-i -`), counted in the same pass in mapDamage's position convention: the columns of the aligned part lined up with the reference, soft clips in the column `S`, 70 positions per end and 25 in the frequency files, and the span on the reference as the length of reads not in pairs. The filters and the choice of reads apply, and `--min-baseq` acts as mapDamage's `-Q`. The frequencies are written as R 4.4.2 writes them. The tables equal mapDamage's but for their first line and the order of the lengths in 8 recorded cases and 7 runs on real data; the differences are D-21 to D-26. `dnacomp.txt` follows with M4-03, and `--emit` takes no other value yet.
- Added with M4-03 ([decision record](docs/decisions/0018-reference-flanks.md)): with `-r`, `composition.tsv` has rows at positions -1 to `-around` before those of the read bases, with the reference bases just outside each end of the molecule on its strand, from the FASTA also for reads with `MD` tags; a clipped end gets none. `--around N` sets how many, 10 unless given; it needs `-r` unless it is 0. The summary file has format 1.2 with them and with `reference_composition`, the bases of the reference sequences that have counted reads, each once, which stands in for the genome composition of `DNA_comp_genome.txt` (D-09) and of mapDamage's `dnacomp_genome.csv`. `--emit mapdamage-2.2.3` writes `dnacomp.txt` as well when `-r` is given. Input that is not sorted by position is noticed, and from then on only the bases around each read are read from the FASTA. The FASTA is read by own code on its `.fai` index, without holding a sequence twice.
- Added with M4-04 ([decision record](docs/decisions/0019-library-and-treatment.md)): `--library ds|ss` and `--treatment none|half|full`, `ds` and `none` unless given. They change no count, table or plot, which hold every substitution in and outside CpG context; they say which counts are the damage of the library. That is `C>T` at the 5' end, and `G>A` at the 3' end of a double-stranded library or `C>T` at that of a single-stranded one; of every reference base without treatment, of those in CpG context after full UDG, and after UDG-half of those in CpG context and at the first position of each end of every one, as PMDtools 0.60 counts with `--deamination`, `--UDGhalf` and `--CpG`, without its slips D-27 and D-28. A base of unknown context is not counted where only CpG context is. The summary file has format 1.3 with the settings and `strata[].deamination`; the report shows that damage first and names it, and `report` reads it from the settings. Every group of `--by` has the kind of the run. With `-r`, the CpG context at the edges of an alignment comes from the FASTA also for reads with `MD` tags, unless `--around 0`.
- Added with M4-05 ([decision record](docs/decisions/0020-pmdtools-files.md)): `--emit pmdtools-0.60` writes `deamination.txt`, `platypus.txt` and `first.txt` of PMDtools 0.60 into `compat/pmdtools/`, in its layout and with Python's numbers, for 30 positions from each end; `--treatment none|half|full` gives PMDtools' modes without option, `--UDGhalf` and `--CpG`. The counts are the same reads as the other files and the context is the reference's, so PMDtools' slips D-27 to D-33 are not reproduced; elsewhere the files are PMDtools' byte for byte. `first.txt` is what PMDtools' `--first` computes, which fails in the release. With `-r`, the reference wins over `MD` tags; the summary file has format 1.4 with `reads.md_differs_from_reference`.
- Added with M4-06 ([decision record](docs/decisions/0021-identity.md)): `identity.tsv` with the identity of each read, the share of its aligned, inserted and deleted bases that are not part of its edit distance, in percent rounded down to tenths; `plots/identity.svg`; the mean edit distance and mean identity of every group in `strata.tsv` and the report; their statistics in the summary file, format 1.5. Bases other than `A`, `C`, `G` and `T` are mismatches, also two equal ambiguity codes, which samtools' `NM` takes as a match. The `NM` tag of the input is not read.
- Added with M4-07 ([decision record](docs/decisions/0022-pairs.md)): `--pairs fragments|reads`, `fragments` unless given. The first read of a pair that was not merged gives the 5' end of its fragment, and the last read, complemented and on the opposite strand, its 3' end; the other end of each read is not counted. A fragment's length is the template length of the first read of a proper pair, and the length filters take it for both reads. `--pairs reads` counts each read as a molecule, as before. The summary file, format 1.6, has `settings.pairs`, `reads.first_mates` and `reads.last_mates`, and the report shows them. `legacy` and the tables of mapDamage and PMDtools count as their tools do.
- Added with M4-08 ([decision record](docs/decisions/0023-mask.md)): `--mask-bed BED` takes the reference bases at the positions of a BED file as `N`, as `bedtools maskfasta` and `samtools calmd` give them to PMDtools in nf-core/eager (#844, #1029), without a new reference or new `MD` tags: in the counts, the CpG context of their neighbours, the reference bases next to the molecules and the files of mapDamage and PMDtools. The edit distances and identities stay those against the reference as it is, and so does `reference_composition`. Regions that overlap or touch count as one; a region without a position masks nothing, where bedtools masks the positions on both sides (D-35). Names that the input lacks mask nothing and are named, and a file without a known name is an input error. The summary file has format 1.7 with `settings.mask` and `reads.masked`, the reads with a masked base under them. `legacy` has no mask.
- Added with M4-09 ([decision record](docs/decisions/0024-library-check.md)): `profile` calls the kind of library that the damage shows, for all reads and each group of the tables, with the sites, rules and cutoffs of the mode check of pmdshodh 0.4.2, and compares it with `--library` and `--treatment`. A disagreement gives a note on standard error, which names the groups that disagree; the summary file has format 1.8 with `strata[].pattern`, and the report a line under the numbers of all reads and of each group. The call changes nothing that is counted, and the kind is never taken from the reads. The sites are sums of the counts of the tables; pmdshodh counts them otherwise for reads shorter than 35 bases and for a `C` before a deletion (D-36, D-37).
- Added with M4-10 ([decision record](docs/decisions/0025-downstream.md)): gargammel 1.3.1 is pinned, and its `mapDamage2prof` and `deamSim -mapdamage` make the same of the `misincorporation.txt` of `profile --emit mapdamage-2.2.3` as of mapDamage's, in 18 golden cases and in `cargo xtask differential` on real data, beside MultiQC. pmd-mask, which has no container, was run with M6-06 ([decision record](docs/decisions/0038-differential-reads.md)): it makes the same of both tables.
- A substitution frequency is the count of the pair divided by the number of times the reference base was under an `A`, `C`, `G` or `T` of the read, both strands together. Reads showing `N` or a deletion there are not in the denominator.
- Reads are left out by flag as OP-08 says, unless `--exclude-flags` says otherwise (M4-01). A read with an unusable `MD` tag is skipped without a reference and counted from it with one (D-17); a read past the end of its reference sequence is skipped (D-18). A read without any `MD` tag when no reference was given ends the run with exit code 2, because that concerns the whole file.
- With `-r`, the bases of a read come from the FASTA, also when it has a usable `MD` tag (M4-05; before, the tag won). A read whose tag gives other bases is counted with those of the FASTA, under `reads.md_differs_from_reference`, with a warning. A read on a sequence that the FASTA lacks, or past its end there, takes its bases from a usable tag. The CpG context of a `C` or `G` at the edge of the alignment comes from the FASTA with `-r` (M4-04), and is `unknown` without it.

`report` as built in M3-05 ([decision record](docs/decisions/0013-report-command.md)):

- `-i FILE`, the summary file of a run of `profile` (`-` for standard input), `-o DIR`, and the options of the plots of `profile`: `--no-plots`, `--no-report`, `--plot-positions`, `--ymax` and `--title`. With the options of the run, the plots and `report.html` are the files `profile` wrote, byte for byte; with others, the files `profile` would have written with them. The title is the file name of the run's input unless given.
- A file of format 1.x is read, with keys that 1.0 does not have passed over. Changed with M4-01: keys that 1.1 does not have; a file of 1.0 is drawn as a run with the default filters. Another format is exit code 3. A file that is not JSON, not a summary file of `profile`, or that has a value that does not fit is exit code 2, with the place of the value in the message; nothing is written then.
- The counters are rebuilt from `counts`, `lengths` and `edit_distance`. The groups stay text until they are drawn, so a file takes about its own size in memory.
- A file written by another version of the program is drawn; the page names both versions.

### Exit codes

| Code | Meaning |
| --- | --- |
| 0 | Success, including valid input with zero usable reads |
| 1 | Usage error |
| 2 | Input error: missing or unreadable file, malformed record, reference mismatch |
| 3 | Unsupported feature requested. This includes a CRAM file of a version other than 3.0 and 3.1, and a summary file of a format other than 1.x |

### Output layout

Native mode, `profile -o out/`:

```
out/
  damageprofiler-rs.json     versioned summary, all strata; tool_name "damageprofiler-rs"
  counts.tsv                 long format: stratum, end, strand, position, ref, read, context, count
  frequencies.tsv            per-position substitution frequencies
  lengths.tsv                length histogram per stratum and strand
  edit_distance.tsv          edit distance histogram
  identity.tsv               identity histogram, in tenths of a percent
  composition.tsv            base composition per position, with reference flanks when -r is given
  report.html                self-contained report
  plots/*.svg
  compat/mapdamage/results_<name>/...    only with --emit mapdamage-2.2.3
  compat/pmdtools/...                    only with --emit pmdtools-0.60
```

Legacy mode writes the 19 files of DamageProfiler 1.1 directly into `-o`, or into `-o/<species>/`, exactly as the Java tool does.

mapDamage-format files are opt-in and live in a subdirectory because MultiQC's mapdamage module matches `5p*_freq.txt` and `lgdistribution.txt` anywhere, which caused nf-core/eager #1179. In legacy mode the files stay where Java puts them.

### Library interface

The command-line tool is a thin layer over a library crate, so the counting engine can be tested without files and reused.

```rust
/// Where reads come from: SAM, BAM, CRAM or a test vector.
trait RecordSource {
    /// A batch of records as the input stores them, to be decoded on another thread.
    type Raw: RawRecords;
    fn header(&self) -> &Header;
    fn read_record(&mut self, record: &mut Record) -> Result<bool, ReadError>;
    fn next_batch(&mut self, batch: &mut Vec<Record>, max: usize) -> Result<bool, ReadError>;
    fn read_raw(&mut self, raw: &mut Self::Raw, size: BatchSize) -> Result<bool, ReadError>;
}

/// Counts records on one thread. Sums stay in the counter and are added up at the
/// end; what depends on the order of the input is handed over batch by batch.
trait Counter: Send {
    type Ordered: Default + Send;
    type Error: Send;
    fn count(&mut self, record: &Record, ordered: &mut Self::Ordered) -> Result<(), Self::Error>;
}

/// Reference sequences for MD-less reads, CRAM decoding and flanks. One sequence
/// is read at a time and shared between threads.
trait ReferenceProvider: Send + Sync {
    fn sequence(&self, name: &[u8]) -> Result<Arc<[u8]>, ReferenceError>;
    fn length(&self, name: &[u8]) -> Option<u64>;
}

/// The reference bases under one alignment, from the MD tag or the FASTA,
/// with one flanking base on each side where known.
struct AlignedReference<'a> { bases: &'a [u8], before: Option<u8>, after: Option<u8> }

/// Receives one call per alignment column and one per read.
trait EventSink { fn column(&mut self, column: &Column); fn read(&mut self, summary: &ReadSummary); }

/// Turns one record into columns (position from each end, ref base, read base,
/// quality, CpG context) in molecule orientation. One implementation per position
/// convention: native, dp-1.1, mapdamage-2.2.3, pmdtools-0.60.
trait AlignmentView {
    fn walk<S: EventSink>(&self, rec: &Record, reference: &AlignedReference, sink: &mut S)
        -> Result<(), WalkError>;
}

/// Integer counters that merge by addition, so results do not depend on thread count.
trait Accumulator: Send { fn merge(&mut self, other: &Self); }

/// Maps a record to its stratum: reference, sample, library, read group.
trait Stratifier { fn key(&self, rec: &Record) -> StratumKey; }
```

A view does not look up the reference itself. The engine resolves the bases under each alignment first, from the MD tag or through a `ReferenceProvider`, and hands them to the view as an `AlignedReference`; a view therefore has no I/O and no failure mode other than a record that contradicts itself. The sink is a type parameter, not a trait object, because `column` is called once per base and must inline.

## 8. Architecture

**Pipeline.** A reader decodes BGZF blocks on several threads and hands batches of records to a worker pool; for CRAM it hands over whole containers, which the workers decode themselves. Each worker walks its records through an `AlignmentView` into thread-local accumulators. The spike in M0-08 measured why the pool is needed: with record handling on one thread, extra decompression threads stop helping after two. Accumulators merge by integer addition at the end. Because addition is commutative and associative and all counters are integers, output is identical for any thread count and any batch order. Floating-point values are computed once, from the merged integers. One thing in `dp-1.1` mode is not a sum: the order in which read lengths are first seen, which the Java tool's statistics depend on (D-19). `FirstSeen` records it per batch, and batches are joined in input order.

As built with M2-01 ([decision record](docs/decisions/0002-threads.md)): the pipeline is `damageprofiler_core::pool`. The thread that starts the run reads batches of raw records, 512 at a time, and puts them into a bounded queue; workers decode them into the record model, resolve the reference bases and count. The queue is a `crossbeam-channel`, which measured the same as the channels of the standard library and 6 to 16 % faster than rayon. `-@/--threads N` is the number of threads at work, 1 by default; with more than one, a quarter of them unpack BGZF blocks and the others count. Two things are joined in the order of the input, not added: the first-seen lengths of `legacy`, and the first ten skipped reads that each command names. A run that fails reports the error that comes first in the input, whichever thread found one first. Reading SAM text goes through the same pool.

**Count structure.** One tensor per stratum: end (5', 3') by strand by position by reference symbol (A, C, G, T, N, gap) by read symbol (A, C, G, T, N, gap), with a context class (CpG, non-CpG, unknown) for reference C and G. A tensor takes 60 counters of 64 bits per end, strand and position (36 symbol pairs, and 24 more for reference C and G in CpG and non-CpG context), which is 192 kB for a window of 100. Every legacy table is a projection of it: the DamageProfiler tables, mapDamage's `misincorporation.txt`, PMDtools' `--deamination` and `--platypus`. Histograms cover length per strand and pairing kind, edit distance, identity and soft-clip counts.

**Memory.** Counters are fixed-size per stratum. Lengths and edit distances are histograms, not lists, and summary statistics are computed from the histograms exactly. Strata are allocated on first use and stored sparsely, so a reference with a million contigs costs memory only for contigs that have reads. mapDamage 2.2.3 allocates densely for every contig in the header, which is why its maintainers removed per-reference output.

**Reference access.** MD tags are used when present. Without MD, or for CRAM and flanks, bases come from an indexed FASTA: for coordinate-sorted input one contig is cached at a time, otherwise bases are fetched by region. The FASTA is never loaded whole. Lowercase bases are folded to uppercase. Sequence lengths are checked against the header.

**Position conventions.** DamageProfiler counts read positions including soft clips, mapDamage counts alignment columns of the aligned part, PMDtools counts read indices including clips and insertions. Each is a separate `AlignmentView`, selected by compatibility mode, so one engine serves all three and a comparison with any tool uses that tool's convention.

**Workspace.** The code is split into three crates.

| Crate | Content |
| --- | --- |
| `damageprofiler-core` | Records, alignment views, accumulators, stratification, writers, Java number formatting, models |
| `damageprofiler-rs` | Command-line binary |
| `xtask` | Golden-file generation, benchmark harness, documentation generation |

**Performance targets.** These are goals to be measured in M7, not claims: at least ten times the throughput of DamageProfiler 1.1 on one thread; peak memory below 1 GB excluding the cached contig, for any number of reads (CRAM files are the exception: their memory grows with the size of the containers times the number of threads, see [the decision record](docs/decisions/0005-cram.md)); near-linear scaling of decoding up to eight threads.

As built with M2-02: nothing that `legacy` or `profile` keeps grows with the number of reads. For each group of reads there is the count tensor, the histograms, for `legacy` the order in which read lengths were first seen, and ten names of skipped reads; every worker thread has its own set until the end of the run. With sixteen threads, 2,147,510,185 records of 30 to 76 bases took 23 to 25 MB ([tests/scale/record.md](tests/scale/record.md)). Memory does grow with the number of distinct read lengths and edit distances, with the number of names given to `-s` times the number of threads, which M2-03 is to bound, and with `-r` by the longest reference sequence that has reads.

As built with M2-03 ([decision record](docs/decisions/0003-strata.md)): the counts of a group of reads go through three forms. A list of the cells in use, four bytes each, while at most an eighth of the cells are in use; a 16-bit number for every cell after that, a quarter of the full size; and the 64-bit tensor described above only when a count has passed 65,535. A run without groups counts into the 64-bit tensor as before. Each worker keeps its groups in a map of its own and hands them over to a store shared by all workers when the map passes its share of 256 MB, so memory is that of every group once and not once per thread. `legacy -s/-sf` uses the same store, looks the groups of a read up by the number of its reference sequence, and gives each name its full table only while its files are written. Four million made-up reads on 958,968 of a million contigs: 5.3 s and 2.2 GB on one thread, 1.6 s with sixteen, of which 0.4 GB is the header itself; about 1.9 kB per group of three reads. Many groups of middle size remain the expensive case, at 12 kB each from a few hundred reads on, and writing a million groups into the tables takes 12 GB of disk, which `--min-reads-per-stratum` is there to avoid.

As built with M2-04: the pool can stop a run at a number of counted records (`pool::run_up_to`). Only a worker knows whether a record it decoded was counted, so the reading thread never hands out more records than could all be counted without passing the number: the number, less what was counted in the batches that have come back, less the records still out. What was handed out is then always a beginning of the input that ends with the read that made the number, so the result is that of an input which ends there, for any number of threads and any batch size. A counter can also be asked whether it wants a record before the record is decoded, which is how records outside the share of `--subsample` cost little.

As built with M2-05 ([decision record](docs/decisions/0005-cram.md)): a batch of a CRAM file is one container, which the reading thread takes out of the file as bytes and the thread that counts its reads unpacks, once and into three vectors for all its records. All threads count; none is set aside for unpacking as for BAM. The reference is given with `-r` and reaches the library through an adapter that keeps two sequences, hands out stretches in uppercase and compares nothing itself: the library checks the checksum of every slice, and the adapter remembers the stretch so that the error can name it. Two defects of noodles 0.122 on files of htsjdk are made up for in this tool: a read beyond the end of its reference sequence made the library panic, so the reference it is handed goes on past its end; and slices of Picard 2.18.9 and cramtools 3.0 whose positions count from −1 were read one base to the right, so the start of every slice is read from the container's bytes and such reads are moved back. A panic of the library on a damaged container is caught and reported as an input error, for which the release build unwinds instead of aborting. Memory is the exception that was announced: each thread holds a container, so 2.9 million reads took 452 MiB with sixteen threads in containers of 10,000 reads and 2.3 GiB in containers of 100,000.

As built with M2-06 ([decision record](docs/decisions/0006-places.md)): a selection is asked about a record before the record is decoded, from its flags, sequence, position and CIGAR string alone, as the share of `--subsample` is. An index does not answer that question; it only leaves out parts of the file. For BAM the index gives stretches of the file, which are read in the order of the file and never backwards, so every record comes once whatever the index says; stretches closer than a block (a megabyte, when threads of their own unpack) are read as one. For CRAM it gives containers, which are handed to the reader as if they were the whole file. What an index says of a slice is not taken for more than it is: a slice that reaches the end of its sequence counts as open-ended, because samtools cuts it there when a read goes further.

As built with M2-07 ([decision record](docs/decisions/0007-speed.md)): the division of threads of M2-01 is replaced. Before a run on a BAM file with more than one thread, the first megabyte of its records is read, and the threads are divided by the share of the work that unpacking is estimated to be, from the packed bytes and the bases of a record: 0.42 for `HG00096.chrom20`, 0.27 to 0.30 for the ancient files. A stream, under any name, gets a third. A sink says how far from the ends of a read it counts (`EventSink::window`), and the views report no other columns. The bases and the `MD`, `RG` and `NM` tags of a BAM record are read by code of this project; anything it does not expect is left to noodles, which then says what is wrong. The summary statistics of `dp-1.1` add a run of equal terms at once, to the bit what one addition after another gives. Micro-benchmarks with criterion are in the crate `benches`, which is not published.

## 9. Libraries and tooling

Versions are pinned in `Cargo.lock`; the list below names the choice and the reason.

| Purpose | Choice | Reason, alternative |
| --- | --- | --- |
| SAM, BAM, CRAM, FASTA, BGZF | `noodles` | Chosen by the spike in M0-08, see [docs/decisions/0001-hts-library.md](docs/decisions/0001-hts-library.md). Pure Rust, MIT, static binaries, already used by pmdshodh. It decoded every CRAM 3.0 and 3.1 file of the spike correctly and matched `rust-htslib` in throughput. I/O sits behind `RecordSource`, so the choice is reversible. |
| Decompression | `libdeflater` | Fastest DEFLATE implementation available to noodles |
| Command line | `clap` 4 (derive) | Help, completions, markdown reference generation |
| Threads | Scoped threads of the standard library and `crossbeam-channel` | Measured in M2-01 against the channels of the standard library, which were as fast, and against `rayon`, which was 6 to 16 % slower ([decision record](docs/decisions/0002-threads.md)). The crate is in the dependency tree already, through the BGZF reader of noodles |
| JSON, tables | `serde`, `serde_json`, `itoa`, `ryu`, own code for Java formatting | `ryu` gives shortest round-trip digits for native output. `dp-1.1` mode has its own implementation of the pre-JDK-19 `Double.toString` in `java_format`, because the target runs on Java 11. Its rules were worked out from the JDK's output, not from its source |
| Hash maps | `rustc-hash` | Fast, deterministic iteration is not relied on; output is always sorted |
| Errors, logging | `thiserror`, `anyhow`, `log` | |
| Optimisation and distributions | `libm`, own code for the likelihoods; and for the fit; no `argmin` and no `statrs` ([decision record](docs/decisions/0027-maximum-likelihood.md)) | The models are small; HKY85 has a closed form, so no linear-algebra crate is needed. `libm` has logarithms and exponentials that are the same on every platform ([decision record](docs/decisions/0026-briggs-likelihood.md)) |
| Random numbers | `rand_chacha` | Stream is stable across platforms and versions, required for reproducible MCMC. Subsampling does not use a stream (M2-04): a stream gives a read the number of its place in the input, and the place changes with the order of the file and with what is read of it. It hashes the read name with SipHash-2-4, in own code checked against the published values |
| Plots | Own SVG and PDF writers | Pure Rust, no R or Java. Decided in M3-02 ([decision record](docs/decisions/0010-plots.md)): own code writes every number of the files, so a plot is the same file on every platform, and adds no crate; `plotters` was not tried. The PDF files of M3-03 are written by own code too, with the standard font Helvetica, instead of with `svg2pdf`, whose text layout would depend on the fonts of the machine ([decision record](docs/decisions/0011-legacy-plots.md)) |
| Tests | `cargo-nextest`, `assert_cmd`, `insta`, `proptest`, `cargo-fuzz`, `cargo-llvm-cov` | |
| Benchmarks | `criterion` (micro), `hyperfine` and GNU `time` (end to end) | |
| Supply chain | `cargo-deny` | Licence and advisory checks |
| Release | GitHub Actions, Bioconda, BioContainers | Linux x86_64 and aarch64 binaries for glibc 2.17 or later, macOS arm64 and x86_64; changed with M8-07 ([decision record](docs/decisions/0051-release-automation.md)) from `cargo-dist` and static binaries |
| Documentation | mdBook or MkDocs Material on GitHub Pages | OP-16 |

Reference tools run only in containers pinned by digest; none of them is a build or runtime dependency.

## 10. Test strategy

### Layers

| Layer | What it covers |
| --- | --- |
| Unit | MD parser, CIGAR walk, reverse complement, each position convention, Java number formatting, statistics from histograms, PMD likelihood, HKY85 matrix |
| Property | Random reads with CIGAR and MD against truth derived from a FASTA; MD path equals FASTA path; accumulator merge is order-independent; counts are conserved |
| Golden, small | Hand-written SAM files, one per behaviour and per deviation in section 6, with expected output generated by the original tool and stored with provenance |
| Differential, real data | Original and rewrite run on the data matrix below; outputs compared by the rules of section 6 |
| Ground truth | gargammel simulations with known Briggs parameters and known deaminated bases, for counting correctness and parameter recovery |
| Downstream | MultiQC run on both outputs must give identical parsed data; the nf-core `damageprofiler` module runs with the binary swapped; pmd-mask and gargammel's `mapDamage2prof` read the mapDamage-format output |
| Fuzz | SAM, MD, CIGAR and legacy argument parsing |
| Determinism | Same output for 1, 2 and 16 threads and across x86_64 and aarch64 |

As built with M2-01, the thread half of the last row is tested at three levels. The pool has unit tests of its own for the order of batches and for which error wins. In the library, both commands' counting runs on every fixture with every reference file, on 20,000 generated reads as BAM and SAM, and on that file cut off and damaged, with 1, 2, 3 and 16 threads and batches from one record up; everything returned has to be equal, the error included. The binary is run with 1, 2 and 16 threads and its files, messages and exit code compared. `cargo xtask differential` repeats each of its runs on real data with eight threads.

As built with M2-08, the platform half is tested by `cargo xtask determinism`. The release build runs both commands 914 times, on every fixture with and without each reference file and on generated reads with the options that change what is counted, and lists a SHA-256 of every file, message and exit code. CI makes the list on Linux x86_64, Linux aarch64 and macOS arm64 for every pull request and fails if they differ. Floating-point methods whose precision Rust leaves open, such as `powi`, `exp` and `ln`, are refused by clippy; an issue that needs one has to show that its numbers are the same everywhere. The record is [docs/decisions/0008-determinism.md](docs/decisions/0008-determinism.md). Since M4-02 it also runs `profile --emit mapdamage-2.2.3` on every fixture with and without each reference file, 1,414 runs in all.

### Golden files and provenance

`xtask golden` runs each original tool in its pinned container and writes the output next to a manifest: tool version, container digest, exact command line, dataset checksum, date. Small goldens are committed. A scheduled CI job regenerates them and fails on drift. AI-generated expectations are never used as goldens; expected values always come from running the original.

### Real-data matrix

rewrites.bio asks for several organisms, platforms and library preparations, and for empty, single-read and very large inputs. The datasets are named in [data/datasets.toml](data/datasets.toml) with accessions and checksums; [docs/datasets.md](docs/datasets.md) shows which dataset covers which row below and which rows have none yet.

| Axis | Values |
| --- | --- |
| Organism and reference size | Ancient human genome; bacterial pathogen (the *M. leprae* file from the Java test suite, *Y. pestis*); large plant genome (barley, the case in eager #173); mitochondrial capture; metagenome with many references; modern sample without damage |
| Library | Double-stranded non-UDG, UDG-half, full UDG; single-stranded non-UDG and UDG |
| Reads | Merged pairs, unmerged pairs, single-end |
| Platform | Illumina four-colour and two-colour chemistry; one non-Illumina dataset if a suitable public one exists |
| Mapper | bwa aln, bwa mem (soft clips), bowtie2 end-to-end and local, MALT-derived SAM (MD without `0` separators), strobealign (PMDtools #15), mapAD, circularmapper |
| Format | SAM, BAM, CRAM 3.0, CRAM 3.1; with and without MD; `=`/`X` CIGAR operators; `N` operators; hard clips; IUPAC codes in read, MD and reference; soft-masked reference; with and without read groups |
| Edge cases | Header only; no mapped reads; one read; reads shorter than the window; reads longer than 100 bases; more than 2^31 records (replicated real data, the case in eager #942); header sequences missing from the FASTA (#1127); reference length mismatch (DamageProfiler #62); reference names with commas (#39) or containing `ref`; truncated file; unsorted input; a million contigs |

As built with M2-02: more than 2^31 records are covered twice, both times as a check of this tool against itself, since DamageProfiler 1.1 keeps a value per read and is not expected to finish on such input. `cargo xtask scale` gives `profile`, `legacy --compat fixed` and `legacy` the records of `jk2067` 17,141 times over as one BAM stream, 2,147,510,185 records, and holds every count against a run on a single copy; the result, with time and peak memory, is in [tests/scale/record.md](tests/scale/record.md). It takes about ten minutes on sixteen threads and is run by hand after changes to counters, reading or writers. With every test run, `counts_beyond_two_to_the_31` multiplies the counters of 2,000 reads by 7,013,249,125 and checks the files written from them.

As built with M1-11: the runs against DamageProfiler 1.1 are listed in [tests/differential/runs.toml](tests/differential/runs.toml) and carried out by `cargo xtask differential`; the result is recorded in [tests/differential/record.md](tests/differential/record.md). They use the datasets that are ready without mapping, to which four small modern files from bwa mem, minimap2 and STAR were added for what those mappers write. The rows of the matrix that need mapped files (other organisms, library types, platforms and bowtie2) got their runs with M7-03, by `cargo xtask bench prepare --verify`; the result is in [benchmarks/inputs.md](benchmarks/inputs.md). CRAM 3.0 got three runs with M2-05; DamageProfiler 1.1 does not read CRAM 3.1. [docs/datasets.md](docs/datasets.md) lists what is and is not compared yet. MultiQC 1.35 reads the output folders of both tools in the same invocation of the harness, and its parsed data has to be equal.

### How the originals were tested

- DamageProfiler ships a 13-read BAM without indels, clips or unmapped reads, and unit tests for Hamming distance and species-list parsing only. The paper's supplement adds three checks, all by eye on plots: a gargammel simulation of one million 55-base fragments whose profile matched mapDamage 2.0, one mitochondrial sample mapped with bowtie2, bwa aln, bwa mem and minimap2, and a MALT metagenome profiled per species. Details are in [the research notes](docs/research/reference-tools.md), section 9. The simulation and the mapper comparison are repeated here as tests with numeric comparison.
- mapDamage 2.2.3 ships a 9-record BAM and two tests: `dnacomp.txt` content and a byte comparison of rescaled reads. Both fixtures are reused here.
- PMDtools ships no tests.

The differential suite therefore goes well beyond what any of the originals tested, and section 6 defines what agreement means where the originals have no tests.

### Continuous integration

Every pull request: format, clippy with warnings as errors, nextest on Linux x86_64, Linux aarch64 and macOS arm64, small goldens, `cargo-deny`, coverage. Nightly: differential tests on medium data and a small benchmark with a regression threshold. Large data and the full benchmark run on demand.

As built with M1-11: the nightly workflow is `.github/workflows/originals.yml`. It runs `cargo xtask golden --check`, which shows that the recorded output is still what the pinned containers produce, and `cargo xtask differential`, the runs on the medium data. It also runs on pull requests that change the harness, the runs, the golden cases or their inputs, the pinned tools or the datasets. The benchmark joins it with M1-12.

As built with M2-08: every pull request also compares the output of the release build on Linux x86_64, Linux aarch64 and macOS arm64 (`cargo xtask determinism`).

## 11. Benchmark strategy

Benchmarking is its own work package (M7). A small benchmark against DamageProfiler 1.1 starts in M1 so regressions are visible from the first working version.

### Tools and tasks

Tools do different things, so they are compared per task, each against the tools that perform that task.

| Task | Tools |
| --- | --- |
| T1 Damage profile, tables only | damageprofiler-rs, DamageProfiler 1.1 and 0.4.9, mapDamage 2.2.3 `--no-stats --no-plot`, PMDtools `--deamination`, bam2prof, pmdshodh `damage`, metaDMG `getdamage` |
| T2 Default run as users invoke it, with plots | damageprofiler-rs, DamageProfiler 1.1, mapDamage 2.2.3 `--no-stats` |
| T3 Per-reference profiles on a metagenome | damageprofiler-rs, DamageProfiler `-sf`, mapDamage 2.2.3, bam2prof `-meta`, metaDMG local mode, PyDamage `analyze` |
| T4 Model estimation | damageprofiler-rs `fit`, mapDamage 2.2.3 with statistics, ngsBriggs, metaDMG `dfit`, PyDamage |
| T5 Rescaling | damageprofiler-rs `rescale`, mapDamage 2.2.3 `--rescale` |
| T6 PMD scoring and filtering | damageprofiler-rs `score`, PMDtools 0.60 in the eager pipe (`samtools calmd`, PMDtools, `samtools view`), pmdshodh `filter`, metaDMG `pmd` |
| T7 Trimming and masking | damageprofiler-rs `trim`, bamUtil trimBam, pmd-mask |

### Fairness rules

- Every tool runs natively on the same machine and storage, with the same input file, in the same version that the golden containers pin. The machine is macOS on Apple silicon (OP-14), where containers run inside a Linux virtual machine and the pinned amd64 images are emulated, so timing a container would measure the emulator. A tool that cannot be installed natively runs in an arm64 Linux container and its figures are marked as such. The environments are locked and committed.
- The headline comparison is single-threaded, because every original is single-threaded. Multithreaded results are a separate series.
- Settings are matched as closely as each tool allows: same window, same read filters, no downsampling. Where settings cannot be matched, the difference is stated next to the result.
- Preprocessing a tool needs is counted: `samtools calmd` and the SAM pipes for PMDtools, index creation where required. Results are given with and without it.
- The JVM gets enough heap to finish, and its start-up time is included. Runs that fail with the Bioconda default heap of 1 GB are reported as such.
- The paper timed reading the file, counting and plotting, as the mean of ten runs on five files, on Ubuntu 18.04 with 16 cores and 64 GB, with DamageProfiler 1.0. T2 repeats that design on the same five samples; T1 leaves plotting out. All originals are timed again here, because figures from another machine cannot be set against ours. What can be compared with the paper is the ratio between tools.
- Three of the paper's five files have to be mapped again from archived reads and will not be byte-identical to the files the authors timed; the report states the read count and size of each next to the paper's.
- Every benchmark run also compares outputs, so no speed figure is reported for a run whose result differs.

### Measurements

| Item | Method |
| --- | --- |
| Wall time, CPU time | `hyperfine`, one warm-up, at least five runs; three for runs over 30 minutes; one for runs that reach the time limit |
| Peak memory | Maximum resident set size as recorded by `hyperfine` 2, checked against `/usr/bin/time -l` |
| Size scaling | Subsamples of one dataset: 1, 10 and 100 million reads, and the full file |
| Thread scaling | 1, 2, 4, 8, 16 threads |
| Data-type variation | Small bacterial reference, human genome, large plant genome, metagenome with many references; BAM and CRAM |
| Cache state | Warm page cache for the headline; one cold run reported separately |
| Architecture | macOS arm64 only. Linux is covered for correctness in CI but not timed; the harness is published so that others can run it there |

As built with M7-01 ([decision record](docs/decisions/0039-benchmark-manifest.md)): `benchmarks/manifest.toml` names tools, inputs and commands, and `cargo xtask bench` checks it, installs the tools and tries every command. All originals run natively, so no container is timed. The JVM uses more than one core beside the one thread of DamageProfiler, so processor time is reported next to wall time.

As built with M7-02 ([decision record](docs/decisions/0040-benchmark-harness.md)): `cargo xtask bench run` times the commands. A first run warms the cache and decides the repeats: five under 2 minutes, three up to 5, none beyond, and a run is stopped after 30.

As built with M7-03 ([decision record](docs/decisions/0041-benchmark-inputs.md)): `cargo xtask bench prepare` makes 21 inputs from public data with pinned tools; [benchmarks/inputs.md](benchmarks/inputs.md) lists them with their checksums. `--verify` compares DamageProfiler 1.1 with `legacy` on each. Loschbour, the largest file of the paper, is left out as too large (50.7 GB), and so is a replicated file: the stream of `cargo xtask scale` covers more than 2^31 records. MALT, strobealign, mapAD and circularmapper have no input.

As built with M7-04 ([decision record](docs/decisions/0042-benchmark-comparison.md)): every original is compared with its counterpart after it was timed, and the report shows no time for one that differs by more than the manifest allows. The tasks are timed on files of 15,000 to 3 million reads, because the slowest originals need 20 minutes and more for 10 million.

As built with M7-05 ([decision record](docs/decisions/0043-scaling.md)): Motala12 with 100,000, 1 million and 10 million reads, and 1 to 16 threads on the 10 million. The whole file is not timed.

As built with M7-06: [docs/benchmarks.md](docs/benchmarks.md) is written by `cargo xtask bench report` around its prose, with charts in `docs/images/benchmarks`; a test fails if it does not match the results. For the run with a cold cache, the input was written past the page cache, because clearing it needs administrator rights.

As built with M7-07 ([decision record](docs/decisions/0044-regression.md)): a job of every pull request builds the program before and after the change and runs both by turns on the same machine. It fails if a command takes over 10% more processor time or memory. This replaces the nightly benchmark with a threshold that section 10 had.

### Reporting

`docs/benchmarks.md` holds the hardware (CPU model, cores, memory, storage, kernel), dataset accessions and checksums, tool versions and digests, exact commands, date, tables and charts, and the raw result files. Where performance varies by data type the report shows it. All numbers come from one machine, an Apple M3 Max with 16 cores and 64 GB running macOS (OP-14). The report says so at the top, and says that no Linux timing exists.

## 12. Documentation

| Document | Content |
| --- | --- |
| README | What it is, install, quick start, credits and citations, AI disclosure, validation status with links to the evidence |
| Installation | Bioconda, container, release binary, cargo |
| Tutorials | One per use case: single genome, metagenome with many references, UDG and single-stranded libraries, rescaling, PMD filtering |
| Command reference | Generated from the `--help` text so it cannot drift, with rendered help screenshots |
| Output reference | Every file and column, the JSON schema |
| Migration guides | From DamageProfiler, mapDamage2 and PMDtools: flag-by-flag mapping tables |
| Methods | Counting conventions, the models, the formulas |
| Compatibility | Targets, equivalence rules, deviations register, upstream-version policy |
| Validation report | Datasets, commands, versions, dates, results, known gaps |
| Benchmarks | As in section 11 |
| nf-core usage | Using the tool in eager, MultiQC integration |
| Project files | `CONTRIBUTING.md`, `CHANGELOG.md`, `CREDITS.md`, `CITATION.cff` |

Screenshots are generated by a script from real example outputs: the SVG plots, the HTML report, the MultiQC sections and the terminal help. They are regenerated on release so they match the released version.

## 13. Milestones and issues

Each issue is done when its tests pass and, where a reference tool exists, the differential test against it passes. Proposed versions: 0.1 after M1, 0.2 after M3, 0.3 after M4, 0.4 after M5, 0.5 after M6, 1.0 after M7 and M8 (OP-15).

### M0: decisions and foundations

- [x] M0-01 Decide the open points in section 14 and record the decisions here
- [x] M0-02 Licence, `CREDITS.md`, `CITATION.cff`, AI disclosure in the README
- [x] M0-03 Install the Rust toolchain; workspace scaffold; rustfmt, clippy and `cargo-deny` configuration
- [x] M0-04 CI for format, lint and tests on Linux x86_64, Linux aarch64, macOS arm64
- [x] M0-05 Reference-tool harness: containers pinned by digest, `xtask golden`, provenance manifest
- [ ] M0-06 Verify at runtime every source-derived finding in [docs/research/reference-tools.md](docs/research/reference-tools.md); one minimal input per finding
- [x] M0-07 Test-data manifest: in-repo fixtures, downloadable medium datasets with checksums, large benchmark datasets
- [x] M0-08 I/O spike: noodles against rust-htslib on BAM throughput and CRAM 3.0/3.1 correctness; decision record
- [x] M0-09 Obtain the DamageProfiler paper supplement (datasets, hardware, per-file runtimes)
- [x] M0-10 `CONTRIBUTING.md`, `CHANGELOG.md`, issue templates, upstream-version policy

### M1: core engine and DamageProfiler 1.1 parity

- [x] M1-01 Record model and alignment walker producing events in molecule orientation; `dp-1.1` and native position conventions
- [x] M1-02 MD parser and reference reconstruction matching htsjdk; indexed FASTA fallback with per-contig cache; SAM and BAM `RecordSource` on noodles
- [x] M1-03 Count tensor and histograms with integer counters
- [x] M1-04 Java number formatting: `Double.toString`, `%.6f`, `BigDecimal.toPlainString`
- [x] M1-05 Summary statistics from histograms, exact and `dp-1.1` variants
- [x] M1-06 Writers for the nine text files and `dmgprof.json`
- [x] M1-07 `legacy` command: argument translation, help and version text, `-s`/`-sf` layout, `-only_merged`
- [x] M1-08 `profile` command with native behaviour; `docs/deviations.md`
- [x] M1-09 Zero-read, header-only and single-read inputs give valid output
- [x] M1-10 Input robustness: content detection, stdin, header and FASTA checks, clear errors
- [x] M1-11 Differential suite against DamageProfiler 1.1 on fixtures and the real-data matrix; MultiQC equality test
- [ ] M1-12 Small benchmark against DamageProfiler 1.1, tracked from here on

### M2: scale and speed

- [x] M2-01 Multithreaded decoding and worker pool; thread-count invariance test
- [x] M2-02 Bounded memory, tested above 2^31 records
- [x] M2-03 All references in one pass; `--by`; sparse strata; `--min-reads-per-stratum`
- [x] M2-04 `--max-reads`, `--subsample`, `--seed`
- [x] M2-05 CRAM 3.0 and 3.1 input: container-level worker pool, reference required and checked, files from writers other than samtools
- [x] M2-06 Region and reference restriction, using the index when present
- [x] M2-07 Profiling and optimisation; criterion micro-benchmarks. Candidate from M1-05: the `dp-1.1` summary statistics repeat one floating-point addition per read, four times over; runs of equal terms can be stepped through without changing a bit
- [x] M2-08 aarch64 build and determinism test across architectures

### M3: plots, report, JSON

- [x] M3-01 Versioned native JSON with a published JSON Schema
- [x] M3-02 SVG plots: damage at both ends, length, edit distance; fixed-axis options
- [x] M3-03 Legacy plot files under the Java file names, including PDF
- [x] M3-04 Self-contained HTML report with a stratum browser
- [x] M3-05 `report` command
- [x] M3-06 Multi-reference summary replacing `<input>_summary.pdf`
- [x] M3-07 Confirm the existing MultiQC module works unchanged; propose native-JSON support upstream

### M4: mapDamage2 and PMDtools counting features

- [x] M4-01 Read filters: flags, MAPQ, base-quality masking, length
- [x] M4-02 mapDamage position convention; `misincorporation.txt`, `lgdistribution.txt` and the two freq files in 2.2.3 format; differential tests
- [x] M4-03 `dnacomp.txt` with reference flanks; genome composition
- [x] M4-04 Library type and UDG treatment that change the counting
- [x] M4-05 CpG stratification; PMDtools `--deamination`, `--platypus`, `--first` tables; differential tests
- [x] M4-06 Edit distance and percent identity per stratum
- [x] M4-07 Unmerged paired-end reads: fragment ends and insert sizes
- [x] M4-08 `--mask-bed`
- [x] M4-09 Library-type check against the observed pattern
- [x] M4-10 Downstream consumers: pmd-mask, gargammel `mapDamage2prof`, MultiQC mapdamage module

### M5: damage models

- [x] M5-01 Briggs-model likelihood in mapDamage's formulation, HKY85 and Jukes-Cantor
- [x] M5-02 Deterministic maximum-likelihood fit with intervals
- [x] M5-03 Seeded MCMC with mapDamage-style output files and options
- [x] M5-04 Correction-probability table from joint posterior draws; the posterior-predictive plot, which needs the same probabilities
- [x] M5-05 Exponential-decay fit per stratum, likelihood-ratio test, q-values across strata
- [x] M5-06 Validation: parameter recovery on gargammel simulations; agreement with mapDamage, ngsBriggs, PyDamage, metaDMG
- [x] M5-07 Defined behaviour and output when data are insufficient

### M6: read-level operations

- [x] M6-01 SAM, BAM and CRAM writing with header and `@PG` handling
- [x] M6-02 `score`: PMD score, `DS` tag, table, filter; library and CpG modes; `pmdtools-0.60` mode
- [x] M6-03 `rescale`: mapDamage algorithm and `MR` tag; byte comparison on mapDamage's fixture and on real data
- [x] M6-04 `trim`: mask or soft-clip per end with library presets; frequency-threshold masking
- [x] M6-05 Profile, score and write in one pass
- [x] M6-06 Differential tests against PMDtools, pmdshodh, bamUtil trimBam, pmd-mask

### M7: benchmark

- [x] M7-01 Benchmark manifest: datasets, tool versions, locked native environments for the original tools, commands per task
- [x] M7-02 Harness: hyperfine, hardware capture, machine-readable results
- [x] M7-03 Dataset preparation: mapping of the raw-read datasets with the paper's recipe, subsample series, MD tags, CRAM conversion, replicated large file; a single-stranded dataset; a differential run against DamageProfiler 1.1 for each prepared file (the rows of the matrix that M1-11 could not cover)
- [x] M7-04 Tasks T1 to T7 for all tools, with output comparison per run
- [x] M7-05 Thread and size scaling
- [x] M7-06 Report with charts and raw data in `docs/benchmarks.md`
- [x] M7-07 Benchmark regression job in CI

### M8: documentation, packaging, release

- [x] M8-01 Documentation site with tutorials
- [x] M8-02 Generated command reference and help screenshots
- [x] M8-03 Output and JSON reference
- [x] M8-04 Migration guides for DamageProfiler, mapDamage2, PMDtools
- [x] M8-05 Validation report, deviations register, upstream-version policy
- [x] M8-06 Screenshot generation for plots, report and MultiQC
- [x] M8-07 Release automation: binaries, checksums, crates.io
- [x] M8-08 Bioconda recipe and container
- [ ] M8-09 nf-core module and nf-core/eager integration
- [ ] M8-10 Release 1.0.0

## 14. Open points

The plan was approved on 2026-12-18 with every recommendation below adopted as the decision. The three points that were still open then, OP-13, OP-14 and OP-19, were decided the same day. Every point is now decided. A decision can be reopened by editing its row and noting the date.

| ID | Question | Decision | Blocks |
| --- | --- | --- | --- |
| OP-01 | **Licence.** The repository started as MIT. DamageProfiler is GPL-3.0, and this plan reads its source and reproduces its behaviour in detail. rewrites.bio advises caution about whether such a rewrite is a derived work. | **GPL-3.0-or-later**, confirmed 2026-12-18, as dedup-rs does. Checked the same day: DamageProfiler and PMDtools are GPL-3.0, mapDamage is MIT. | M0-02 |
| OP-02 | **How far does `dp-1.1` mode reproduce bugs?** D-01 (edit distance all zero), D-02 (missing tab) and D-03 (off-by-one statistics shown by MultiQC) are the hard cases. | Reproduce all three, so that `diff -r` against the Java output is empty and adoption is a one-line change that anyone can verify. The `legacy` command defaults to this mode and prints one line naming the active bug reproductions; `--compat fixed` gives corrected files. `profile` is always correct. | M1-05, M1-06 |
| OP-03 | **Is DamageProfiler 0.4.9 a compatibility target?** eager 2.x pins it; its flags and layout differ from 1.1. | No. Target 1.1 only; benchmark 0.4.9. | M1-07 |
| OP-04 | **Binary name.** A drop-in needs to answer to `damageprofiler`, which collides with the Java package in Bioconda. | Ship `damageprofiler-rs`; behave as `legacy` when invoked under the name `damageprofiler`; let the nf-core module call `damageprofiler-rs legacy`. No `damageprofiler` file in the Bioconda package. | M1-07, M8-08 |
| OP-05 | **mapDamage target.** Release 2.2.3 or unreleased master. | 2.2.3. Master's per-library split is available natively through `--by library`. | M4-02 |
| OP-06 | **PMD scoring and pmdshodh.** Reimplement, depend on it, or leave scoring to it. Also: PMDtools tag 0.60 or master as the byte-level target. | Implement scoring in the shared engine, since the formula is small and it lets profile and score share one pass, and validate against both PMDtools and pmdshodh. Target the 0.60 tag, which is what Bioconda ships. The pmdshodh author is not contacted beforehand (OP-19, 2026-12-18); pmdshodh is credited in `CREDITS.md`. | M6-02 |
| OP-07 | **HTS library.** noodles or rust-htslib. | **noodles**, confirmed by the spike on 2026-12-18 ([decision record](docs/decisions/0001-hts-library.md)). Consequences: mismatches in CRAM input are always computed from the reference, because noodles does not regenerate MD; threaded CRAM decoding is our own container pool (M2-05). | M0-08 |
| OP-08 | **Native defaults that differ between tools.** Soft clips: do clipped bases shift positions? Read filters: which flags are excluded by default? | Positions count from the molecule end, so clipped bases shift positions but are not themselves counted as matches, mismatches or composition. Exclude unmapped, secondary, supplementary, QC-fail and duplicate reads by default, as mapDamage does. | M1-01, M4-01 |
| OP-09 | **Unmerged pairs.** Treat the 5' end of each mate as one end of the fragment and take length from the template length? | Yes, in native mode, in M4. Until then, paired reads are handled as DamageProfiler handles them. Built with M4-07 ([decision record](docs/decisions/0022-pairs.md)): the default of `profile`, the first read giving the 5' end and the last read the 3' end, the template length of a proper pair the length; `--pairs reads` counts each read as a molecule. | M4-07 |
| OP-10 | **Which models belong in 1.0?** | Both the Briggs fit (needed for rescaling) and the per-stratum exponential fit with a significance test. PyDamage's predicted-accuracy classifier stays out: its coefficients are GPL-3.0 and it needs separate validation. | M5 |
| OP-11 | **Numeric tolerances** for PMD scores, MCMC summaries and model fits (section 6). | PMD score equal at three decimals. Posterior means within the larger of three Monte Carlo standard errors and 0.005 of the mean over 20 mapDamage runs. Fits within 0.01 absolute of the simulated truth at 100,000 reads. To be revised once real numbers exist. For the damage model with HKY85, mapDamage's estimates come from a transposed matrix (OP-20), so the tolerance against its runs applies with `--jukes-cantor`; with HKY85 the difference is measured and reported. | M5-06, M6-06 |
| OP-12 | **Plots and GUI.** Same file names and content without pixel identity; no GUI. | Yes to both. The HTML report takes the GUI's role. | M3 |
| OP-13 | **Datasets.** Which public datasets fill the matrix in section 10, and where large files are stored. | Decided 2026-12-18: cover every row of the matrix; reuse the five samples of the paper's Table S1 so the benchmarks relate to the published ones; one dataset per library type; nf-core/test-datasets for CI-sized files. Nothing is stored by this project: files are downloaded from ENA and the other original sources and verified by checksum. The result is [data/datasets.toml](data/datasets.toml). A single-stranded library was added with M7-03; its reads look UDG-treated, so one without treatment is still missing. | M0-07, M0-09 |
| OP-14 | **Benchmark machine and orchestration.** | Decided 2026-12-18: the only machine available is the development machine, an Apple M3 Max running macOS. All benchmarks run there, natively; section 11 holds the consequences. A manifest-driven script, not a workflow manager, so the commands in the report are the commands that ran. | M7 |
| OP-15 | **Release cadence.** Is 0.1 the drop-in, with 1.0 only after the benchmark? | Yes, as listed in section 13. | all |
| OP-16 | **Documentation tooling and MultiQC.** mdBook or MkDocs Material; extend MultiQC's damageprofiler module for the native JSON or add a new module. | MkDocs Material on GitHub Pages. Extend the existing module to accept `tool_name: damageprofiler-rs`, as was done for dedup-rs. As built with M3-07 ([decision record](docs/decisions/0015-multiqc.md)): the change to MultiQC's DamageProfiler module, which reads the numbers of all reads from `damageprofiler-rs.json`, is in `contrib/multiqc/damageprofiler-rs.patch`, tested against MultiQC main, and is to be submitted after the first release. `legacy` output needs no change. | M3-07, M8-01 |
| OP-17 | **Tracking.** Keep the checkboxes here, or mirror milestones and issues to GitHub. | Mirror to GitHub after approval; this file stays the source for scope and decisions. | M0-01 |
| OP-18 | **Toolchain on this machine.** Rust is not installed; reference tools need Docker images. | Install Rust with rustup; pull the pinned images when M0-05 starts. | M0-03 |
| OP-19 | **Governance and outreach.** Who is named as maintainer, and whether to inform the DamageProfiler, mapDamage and pmdshodh authors before the first release. | Decided 2026-12-18: the repository owner is the only maintainer. Nobody is contacted before a release. Every tool, method and dataset used is credited in `CREDITS.md`, and that file is updated in the same change that starts using one. | M0-02 |
| OP-20 | **mapDamage's transposed HKY85 matrix.** Follow mapDamage 2.2.3, or use the matrix that the likelihood needs? | Decided 2026-12-27: the correct matrix, in the fit, the MCMC and the correction probabilities, without an option for the transpose ([decision record](docs/decisions/0026-briggs-likelihood.md), D-38). | M5-01 to M5-04 |

## 15. Risks

| Risk | Mitigation |
| --- | --- |
| Java number formatting cannot be reproduced in every case | Did not materialise in M1-04: five million values, among them a thousand at every binary exponent, are formatted as OpenJDK 11.0.9.1 formats them, in all three ways. The fallback rule in section 6 stays for a value that a later comparison may turn up |
| Source-derived findings about the originals are wrong | M0-06 verifies each at runtime before any code depends on it |
| CRAM 3.1 support in the chosen library is incomplete | The M0-08 spike found no decoding failure in files written by samtools 1.25 with every 3.1 profile. M2-05 tested files of fourteen other writers and found two defects of the library on files of htsjdk, neither in a 3.1 method; both are worked around ([decision record](docs/decisions/0005-cram.md)). I/O stays behind a trait |
| Scope of three tools plus models delays the drop-in | Tiers; 0.1 contains only M1 |
| Model fits disagree with mapDamage for reasons in mapDamage (open issues #64, #65) | Compare on simulated truth as well; document each disagreement; report upstream only after manual reproduction |
| Duplicated effort with pmdshodh | OP-06: scoring shares the profiling pass, which pmdshodh cannot offer; pmdshodh is a validation target and is credited |
| Benchmark seen as unfair | Section 11 rules; commands, environments and raw data published; the single-machine, macOS-only limitation stated at the top of the report |
