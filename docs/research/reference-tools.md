# Reference tools: what the scouting found

Recorded 2026-12-18 as the basis for [PLAN.md](../../PLAN.md).

**How this was obtained.** The sources of DamageProfiler, mapDamage and PMDtools were read, issues were read through the GitHub API, and two real DamageProfiler output directories were inspected. Sections 1 to 6 were written without running any tool, so everything in them is derived from source unless it says "confirmed in real output". Section 8 records which findings have since been confirmed by running the pinned tools (issue M0-06). Section 7 lists what could not be checked at all.

## 1. DamageProfiler (Java)

### Versions

| Fact | Detail |
| --- | --- |
| Latest release | 1.1, 2020-10-16; jar re-uploaded 2020-10-18 (`DamageProfiler-1.1-java11.jar`, sha256 starts `009a5d6a`), the file Bioconda ships |
| Git tag `v1.1` | Points at the same commit as `v1.0`; it is not the 1.1 code |
| Master (`a1e9a13`, 2023-11-18) | Has two unreleased fixes for missing tabs in `misincorporation.txt` (PRs #51, #52) |
| Bundled libraries | htsjdk 2.23.0, commons-cli 1.3.1, Gson 2.2.2, commons-math3 3.5, jfreechart 1.5.0, itextpdf 5.5.13.2 |
| nf-core/eager 2.x | Pins 0.4.9 because later versions need Java 11; nf-core/modules uses 1.1 |

### Command line (1.1)

All options except help and version are single-dash with multi-character names and no long form (`UserOptionsParser.java:33-145`).

| Flag | Default | Meaning |
| --- | --- | --- |
| `-h`, `--help` | | Help, exit 0 |
| `-v`, `--version` | | Prints `DamageProfiler v1.1` |
| `-i` | required | Input SAM, BAM or CRAM |
| `-o` | required | Output folder |
| `-r` | none | Reference FASTA |
| `-t` | 25 | Positions in the damage plot, the freq files and the JSON arrays |
| `-s` | none | Reference names, comma-separated |
| `-sf` | none | File with one reference name per line; wins over `-s` |
| `-l` | 100 | Positions counted per end; effectively fixed at 100 (see bugs) |
| `-title` | input basename | Plot title |
| `-yaxis_dp_max` | 0.4 | Damage-plot y maximum; 0 means automatic |
| `-color_c_t`, `-color_g_a`, `-color_insertions`, `-color_deletions`, `-color_other` | red, blue, magenta, green, grey | Line colours |
| `-only_merged` | off | Only mapped reads whose name starts with `M_` |
| `-sslib` | off | Cosmetic: the G>A line is not drawn thick |

Running without arguments starts the JavaFX GUI.

0.4.9 differs: long options exist, `-yaxis_damageplot` instead of `-yaxis_dp_max`, output goes to `<o>/<input basename>/`, there is `identity_histogram.pdf` and no `editDistance.txt` or SVG, species matching is by substring. The `dmgprof.json` keys are the same.

### Exit behaviour

| Situation | Behaviour |
| --- | --- |
| `-i` or `-o` missing | Prints help, exit 0 |
| Input file not found | Message, exit 0 |
| File cannot be opened by htsjdk | "Invalid SAM/BAM file", exit 255 |
| CRAM without `-r`; no MD and no reference | Exit 1 |
| Zero usable reads without `-s` | NullPointerException |

### Input handling

- Format is chosen by file extension only (`.sam`, `.bam`, `.cram`); no stdin.
- With `-r`, the whole FASTA is loaded into memory even if every read has an MD tag.
- Per read, MD is used when present; otherwise MD is computed from the cached reference. An MD tag that htsjdk cannot use is recomputed from the reference when `-r` is given and ends the run otherwise; see section 8 for the details.
- Reference names are stored after splitting on the substring `ref`, but looked up by the raw name, so MD-less input whose reference names contain `ref` crashes.
- No check of FASTA lengths against the header (#62).
- Only the unmapped flag is checked. No filter for duplicate, secondary, supplementary, QC-fail, MAPQ or length. No paired-end logic.
- `-s`/`-sf`: exact name match; the BAM is read once per species; each species writes to `<o>/<species>/`; with more than one species a summary PDF is added.

### Counting

- Everything goes through htsjdk `makeReferenceFromAlignment`, which yields a pseudo-reference of read length: read base on a match, MD base on a mismatch, `-` at insertions, `0` at soft clips; deletions and `N` operators are omitted.
- Positions are therefore read coordinates including soft-clipped bases. A `5S45M` read has its first aligned base at position 6.
- Reverse-strand reads are reverse-complemented together with the pseudo-reference, so 5' and 3' refer to the sequenced molecule.
- Frequency of X>Y at position i = (forward + reverse count) / (forward + reverse count of reference base X at i); 0 if the denominator is 0. Only positions below `-t` are normalised.
- Indel frequencies divide by the sum of reference A, C, G, T at the position; the `->ACGT` and `ACGT>-` columns are sums of four normalised values.
- Length is the full read length including soft clips, split by strand.
- Edit distance is the Hamming distance between read and pseudo-reference: mismatches plus inserted plus soft-clipped bases; deletions are not counted.
- Confirmed in real output: 5' C>T at position 1 = (37+35)/(934+906) = 0.0391304347826087.

### Number formatting

| Output | Java formatting |
| --- | --- |
| `5pCtoT_freq.txt`, `3pGtoA_freq.txt` | `BigDecimal.valueOf(d).toPlainString()` |
| `*_freq_misincorporations.txt` | `String.format("%.6f")`, which rounds half-up on the decimal digits of `Double.toString` and can differ from exact binary rounding |
| `misincorporation.txt` | `Double.toString`: `12.0`; scientific from 10^7 |
| `DNA_comp_genome.txt`, JSON numbers | `Double.toString`; scientific below 10^-3; `NaN` possible |
| Log statistics | `DecimalFormat` in the JVM default locale |

`Double.toString` changed in JDK 19 for some values, so byte-identity is defined against one JDK. The target is OpenJDK 11.0.9.1, the runtime of the pinned container.

What that runtime prints was recorded for 1.26 million values, to find the rules, and for another five million, to check the Rust code (M1-04). The rules, as far as its output shows them:

- The digits come from digit generation in the manner of Steele and White (1990), stopping when the digits so far, or those plus one in the last place, are closer to the value than half the gap to the next double. The interval is open: the double nearest to 10^23 is `9.999999999999999E22`.
- For a power of two the narrower gap, the one below it, is used on both sides. `Double.toString(Math.pow(2, -24))` is `5.9604644775390625E-8`, one digit more than needed. This also happens for frequencies: 1/16777216 is such a value.
- When stopping and rounding up are both possible, the nearer wins; an exact tie goes to the even digit.
- Whole numbers from 2^53 up to 2^63 are printed from their exact digits with the last one or two dropped and rounded: none dropped below 2^58, one from 2^58, two from 2^61.
- A value in scientific notation gets a second digit even if one identifies it (`4.9E-324`), unless a power of ten lies within the interval above it (`1.0E-323` for the second-smallest double). Only the first few subnormal numbers show this.
- From 2^84 up to 2^85 about one value in thirty keeps a last digit that is one too low, for example `2.1921124692301546E25` for 21921124692301546975657984. The pattern fits a sum of two signed 64-bit numbers that wraps around. No other binary exponent showed it among a thousand random values each.
- `%.6f` rounds those digits half-up. `BigDecimal.valueOf(d).toPlainString()` is the text of `Double.toString` without the exponent, with the trailing `.0` of scientific notation kept as a digit: `1.0E-5` becomes `0.000010`, `1.0E7` becomes `10000000`, `-0.0` becomes `0.0`. For `NaN` and the infinities it throws `NumberFormatException`.

`damageprofiler-core::java_format` follows these rules and agrees with the JDK on all values compared. None of it is taken from the JDK's source.

JSON key order is Java hash-map order; observed top-level order: `metadata, lendist_fw, dmg_5p, summary_stats, dmg_3p, lendist_rv`.

### Summary statistics

`OutputGenerator.computeSummaryMetrics` fills a commons-math3 3.5 `DescriptiveStatistics` from the two hash maps of read lengths, forward then reverse, and takes mean, standard deviation and the 50th percentile from it. What M1-05 found by running that code in the container (`tests/golden/java11/length-statistics`, 621 length distributions):

- The loop runs `occurrences + 1` times per length, so every length that occurs on a strand is counted once too often (bug 3 below).
- The mean is the sum divided by the number of values, plus a correction: the sum of the deviations from that first estimate, divided by the number of values. The variance is the sum of squared deviations from the mean, less the squared sum of deviations divided by n, over n - 1. Both are running floating-point sums over the single values, so their last digits depend on the order of the values.
- That order is the iteration order of `HashMap<Integer, Integer>`: slot by slot, and within a slot in the order of insertion, which is the order in which the lengths are first seen in the input. Two inputs with the same reads in a different order can therefore give a different last digit.
- The table has 16 slots at first and doubles when it holds more keys than three quarters of its slots. A ninth key in one slot doubles a table of fewer than 64 slots at once; in a larger table the slot becomes a tree, and the order within it is no longer the order of insertion. `java_hash` does not reproduce the order within a tree and reports such a map as uncertain (deviation D-19). Of the 1,242 recorded maps it reports 102, and for 95 of those the order of insertion is indeed not Java's order. The other 1,140 are reproduced.
- The median is the value at position (n + 1) / 2 of the sorted values, or half-way between the two neighbours. With no values at all, the three numbers are `NaN`.
- `summary_stats` in `dmgprof.json` is reproduced to the last digit for the 14 golden cases that `tests/dp11_view_against_java.rs` runs through reader, resolver and view.

### Output files

Header used by most files:

```
# table produced by DamageProfiler
# using mapped file <-i as given>
# Sample ID: <basename of -i, with extension>
```

| File | Layout |
| --- | --- |
| `5pCtoT_freq.txt` | Header; `pos\t5pC>T`; rows 1..t; no trailing newline |
| `3pGtoA_freq.txt` | Header; `pos\t3pG>A`; position 1 is the 3' terminal base; no trailing newline |
| `5p_freq_misincorporations.txt` | Header; `Pos C>T G>A A>C A>G A>T C>A C>G G>C G>T T>A T>C T>G ->ACGT ACGT>-`; Pos 0..t-1 |
| `3p_freq_misincorporations.txt` | Same columns; Pos t-1 down to 0 |
| `misincorporation.txt` | Header; 30 columns `Chr End Std Pos A C G T Total G>A C>T A>G T>C A>C A>T C>G C>A T>G T>A G>C G>T A>- T>- C>- G>- ->A ->T ->C ->G S`; blocks `3p +`, `3p -`, `5p +`, `5p -`; counts printed as doubles |
| `lgdistribution.txt` | Header plus `# Std: strand of reads`; `Std\tLength\tOccurrences`; `+` rows then `-` rows, ascending |
| `editDistance.txt` | `#Edit distances for file:<i>`; `Edit distance\tOccurrences` |
| `DNA_comp_genome.txt` | Header; "DNA base frequencies Sample" block; blank line; "DNA base frequencies Reference" block |
| `DNA_composition_sample.txt` | Header; `Chr End Std Pos A C G T Total`; four blocks; integers |
| `dmgprof.json` | Gson pretty print, two-space indent |
| `DamagePlot.pdf`, `DamagePlot_five_prime.svg`, `DamagePlot_three_prime.svg` | |
| `Length_plot.pdf`, `Length_plot_combined_data.svg`, `Length_plot_forward_reverse_separated.svg` | |
| `edit_distance.pdf`, `edit_distance.svg` | |
| `DamageProfiler.log` | Always in `<o>/`, appended across runs |

What M1-06 found when writing these files from the counters and comparing them byte for byte with the Java tool's (`tests/legacy_files_against_java.rs`, 19 cases):

- The `Chr` column is the reference name if all reads that passed the filters are on one reference sequence, and empty otherwise. Reads that are skipped later still count for this, and for whether `misincorporation.txt` gets rows at all.
- `-t` sets the number of rows of the four frequency files and the length of `dmg_5p` and `dmg_3p`; the count tables always have 100 positions. `-sslib` changes none of the text files.
- The headers carry the `-i` argument as given, with its directories. The sample name is its last component.
- `editDistance.txt`: the distances go through a `HashSet<Integer>` sized for the number of reads into a `HashMap<Double, Integer>`, and the rows come in that map's order. `Double` keys of small whole numbers share few hash slots, so the order is neither ascending nor that of the input: `32.0, 33.0, 34.0, 38.0, 20.0, 10.0` in one recorded list (`tests/golden/java11/edit-distance-order`, 457 lists). The number of reads decides the size of that first table: room for `(int) (reads / .75f) + 1` elements, at most 2^30 slots, and from about 1,610 million reads on the sum overflows and the table starts with 16 slots. Distances below the number of slots come out of the set in ascending order, so the number of reads changes the rows only when that table is small: in a file with few reads, and again from about 1,610 million reads on. Recorded from the Java runtime in `java11/edit-distance-order-large` with a collection that reports a size without holding the elements.
- `dmgprof.json`: Gson 2.2.2 with pretty printing. Top-level keys come in the order `metadata, lendist_fw, dmg_5p, summary_stats, dmg_3p, lendist_rv`; `metadata` holds `tool_name, version, sample_name`; `summary_stats` holds `std, median, mean_readlength`. The length maps are filled in ascending order and printed in hash-map order. Gson escapes `<`, `>`, `&`, `=` and `'` in strings: the sample `it's=a&b.sam` is written `it\u0027s\u003da\u0026b.sam`. The file does not end with a line feed.
- When every read is skipped, the base frequencies in `DNA_comp_genome.txt` are `NaN`, and Gson refuses to write `NaN` summary statistics: the run ends with exit code 1 after eight files, without `dmgprof.json` and `editDistance.txt` (`damageprofiler/all-reads-skipped`).

### What MultiQC reads

Module `damageprofiler`, files matching `*dmgprof.json`. All keys are required:

- `metadata.sample_name`, `metadata.version`
- `dmg_5p`, `dmg_3p`: arrays, index 0 is the terminal base; the first two values go to General Stats
- `lendist_fw`, `lendist_rv`: objects whose keys and values must parse as integers
- `summary_stats.std`, `summary_stats.median`, `summary_stats.mean_readlength`

MultiQC's `mapdamage` module also matches `3pGtoA_freq.txt`, `5pCtoT_freq.txt` and `lgdistribution.txt` in a DamageProfiler directory, which caused nf-core/eager #1179.

### What reads mapDamage's `misincorporation.txt`

- gargammel 1.3.1, `mapDamage2prof` and `deamSim -mapdamage` (each with its own copy of the parser, in `src/mapDamage2prof.cpp` and `src/deamSim.cpp`): skips exactly three lines, takes the fourth for the column names and requires the twelve after the ninth to be substitutions such as `G>A`. A table of mapDamage's `-Q` has a fourth comment line, and both stop with `Parsing error for misincorporation file … wrong header field` (M4-10).
- pmd-mask 0.3.2 (`src/misincorporation/mod.rs`): reads it as tab-separated with a line of column names, skips lines that begin with `#`, and uses `Chr`, `End`, `Std`, `Pos`, `C`, `G`, `C>T` and `G>A`. Run with M6-06: it makes the same of the tables of this tool and of mapDamage.

### Bugs in the released 1.1

| # | Bug | Evidence |
| --- | --- | --- |
| 1 | `editDistance.txt` occurrences always 0; rows in hash order with keys like `0.0` | `OutputGenerator.java:777`; issue #63; confirmed in real output |
| 2 | `misincorporation.txt`: tab missing between `G>T` and `A>-` in the `3p -`, `5p +`, `5p -` blocks | Jar constants; confirmed in real output |
| 3 | Summary statistics add each distinct length occurrences+1 times per strand | `OutputGenerator.java:590-623`; confirmed: JSON says mean 49.6168, true mean 49.4881 |
| 4 | `-l` reset to a hard-coded 100 after the first read; `-l` below 100 or `-t` above `-l` crash | `Frequencies.java:685-687, 782` |
| 5 | `->T` insertions never counted; reverse-strand C/G/T insertions dropped from the 5' curve | `Frequencies.java:775-777, 904-906` |
| 6 | Deletions never counted; all `X>-` columns are 0 | htsjdk pseudo-reference omits deletions |
| 7 | `DNA_comp_genome.txt` is computed from 100-base read windows, not the genome | `OutputGenerator.java:206-238` |
| 8 | Indel curves mirrored on the 3' plot | `OutputGenerator.java:817-853` |
| 9 | Log: locale-dependent numbers, inverted percentage, "Output folder: null" | `StartCalculations.java:106, 198` |
| 10 | Memory grows with read count; arrays fail above about 1.07 billion values | Issues #50, #57, #61 |

### Open upstream issues

| # | Title | Kind |
| --- | --- | --- |
| 63 | Edit distance txt files have 0 counts | Bug |
| 62 | Reference length should be checked against BAM | Validation |
| 61, 50 | Heap size, OutOfMemoryError | Memory |
| 60 | How to run in computing cluster | Question |
| 59 | Read processing gets cripplingly slow over time | Performance |
| 58 | Add an option to subsample the input | Feature |
| 54 | Rescale | Feature; maintainers: not planned |
| 39 | Relax reference name validation | Robustness |
| 10 | Performance improvements required | Performance |
| 7 | Add tests for publication | Testing |

### Tests and published benchmark

- Test data: one BAM with 13 single-end reads on *M. leprae*, no indels, clips, unmapped reads or missing MD tags. Unit tests cover Hamming distance and species-list parsing; there is no end-to-end test.
- Paper (Neukamm, Peltzer, Nieselt 2021, Bioinformatics 37:3652, doi:10.1093/bioinformatics/btab190), main text as relayed by a fetch tool: runtime compared with mapDamage2 and PMDtools on five files of different sizes and reference genomes, timing only substitution counting and output generation; on average 5.5 times faster than mapDamage2 and 174.6 times faster than PMDtools; PMDtools did not finish within 48 hours on two files. Accuracy was shown on a simulated dataset. No memory figures or hardware in the main text.
- The supplement (per-file runtimes, read counts, hardware, simulation parameters) was not retrieved.

## 2. mapDamage2

### Versions

| Line | Version | Tabulates by | Notes |
| --- | --- | --- | --- |
| Release | 2.2.3 | Reference (`Chr` column) | Writes the two freq files; has two tests |
| Master | 2.3.0a0, unreleased | Sample and library | No `Chr` column, no freq files, no tests |

### Counting (2.2.3)

- Read filter, not configurable: unmapped, secondary, QC-fail, duplicate and supplementary records are dropped. No MAPQ filter.
- Only the aligned part of the read is used; soft-clipped bases are excluded, so position 1 is the first aligned base.
- Gaps are inserted into read and reference; positions are alignment columns, so a gap shifts later positions.
- Reference `N` operators are not handled.
- A base below `-Q` becomes `N` in read and reference.
- Reverse reads: read and reference are reverse-complemented.
- For the first `--length` (70) columns from each end: the reference-base count is incremented when both symbols are in `ACGT-` and the reference is not a gap; a differing pair increments `ref>read`, which covers the 12 substitutions, deletions and insertions.
- Soft clips of n bases add 1 to column `S` at positions 1..min(n, length).
- Reference flanks: `--around` (10) bases before and after, truncated at contig ends, swapped and reverse-complemented for reverse reads.
- Length is the reference span of the alignment, not the read length; paired reads are skipped in 2.2.3.

### Output files (2.2.3)

| File | Layout |
| --- | --- |
| `misincorporation.txt` | Comment lines; `Chr End Std Pos A C G T Total G>A C>T A>G T>C A>C A>T C>G C>A T>G T>A G>C G>T A>- T>- C>- G>- ->A ->T ->C ->G S`; one row per contig in the header, end, strand and position; integers |
| `dnacomp.txt` | `Chr End Std Pos A C G T Total`; for `5p`, positions -around..-1 are upstream reference bases and 1..length are read bases; for `3p`, -length..-1 are read bases and 1..around are downstream reference bases |
| `lgdistribution.txt` | Comments; header `Std\tLength\tOccurences ` with that spelling and a trailing space; rows in first-seen order |
| `5pCtoT_freq.txt`, `3pGtoA_freq.txt` | Written by the R plotting script, so absent with `--no-plot`; `pos\t5pC>T`; positions 1..`--readplot` (25); frequency summed over contigs and strands |
| `dnacomp_genome.csv` | `A,C,G,T` and one row of genome-wide fractions |
| `Stats_out_MCMC_iter.csv`, `_iter_summ_stat.csv`, `_correct_prob.csv`, trace, histogram and posterior-predictive PDFs | See below |
| `Fragmisincorporation_plot.pdf`, `Length_plot.pdf`, `Runtime_log.txt` | |

### Damage model

Data: `misincorporation.txt` summed over contigs and strands, positions 1..`--seq-length` (12) at each end.

For position i and reference base X, the observed read bases are multinomial:

- p(A) = Θ[X,A] + Θ[X,G]·p_GA
- p(C) = Θ[X,C]·(1 − p_CT)
- p(G) = Θ[X,G]·(1 − p_GA)
- p(T) = Θ[X,C]·p_CT + Θ[X,T]

with p_CT(i) = ν_i·(λ_i·δ_S + (1 − λ_i)·δ_D) and p_GA(i) = (1 − ν_i)·(λ_i·δ_S + (1 − λ_i)·δ_D).

| Parameter | Meaning | Prior |
| --- | --- | --- |
| Theta | Substitution rate between sample and reference | N(1, 500²), non-negative |
| Rho | Rate of transversions relative to transitions in HKY85 (corrected with M5-01: the code multiplies the transversions); fixed at 1 with `--jukes-cantor` | N(1, 500²), positive |
| DeltaD | Deamination probability in double-stranded context | Uniform(0, 1) |
| DeltaS | Deamination probability in single-stranded overhangs | Uniform(0, 1) |
| Lambda | Overhang termination probability | Uniform(0, 1) |
| LambdaRight | Same for the 3' end, with `--diff-hangs` | Uniform(0, 1) |
| LambdaDisp | Negative-binomial size, with `--var-disp` | Half-normal |

- Θ is `exp(Q)` for HKY85 with base frequencies from the genome composition. The code returns its transpose (D-38 in [deviations.md](../deviations.md#the-damage-model)).
- λ_i derives from the cumulative overhang-length distribution (geometric by default).
- ν_i is not sampled: 1 everywhere with `--single-stranded`; 1 at 5' and 0 at 3' with `--fix-nicks`; otherwise the ratio (CT/C)/((GA/G)+(CT/C)) per position, smoothed with a GAM unless `--use-raw-nick-freq`.
- Sampler: `--rand` (30) Nelder-Mead starts, `--adjust` (10) burn-in rounds of `--burn` (10000) iterations with proposal tuning, then `--iter` (50000) Metropolis iterations updating one parameter at a time. No seed is set, so runs are not reproducible.
- Correction probabilities per position: C.T = Θ[C,C]·p_CT / (Θ[C,C]·p_CT + Θ[C,T]) and the analogue for G.A, averaged over posterior draws.
- Known defects: parameters are drawn independently for the correction table (open #64); a stale vector with `--diff-hangs` (open #65).

### Rescaling

1. Load the correction table; keep positions within `--rescale-length-5p` and `--rescale-length-3p`.
2. Unmapped reads and reads without qualities are written unchanged.
3. Paired reads are rescaled only if they face inward on the same contig, and then with the 5' table only; other paired reads are written unchanged.
4. Only read T on reference C, or read A on reference G, is changed.
5. With p the correction probability at the position and ε = 10^(−Q/10): ε' = 1 − (1 − ε)(1 − p), Q' = round(−10·log10(ε')), rounding half to even.
6. Tag `MR:f` holds the sum of p over rescaled bases, five decimals. A read that already has `MR` aborts the run.

### Tests, issues, performance

- Tests: `dnacomp.txt` content on a 9-record BAM, and a byte comparison of rescaled reads against `test.rescaled.correct.sam`.
- Open issues: #65 and #64 (above), #41 (per-reference column removed in master because of memory and table size on fragmented assemblies).
- Performance: single-threaded Python over pysam; three FASTA fetches per read; dense counters for every contig in the header; R, GSL and a C++ compiler needed for the model.

## 3. PMDtools 0.60

### Versions

| Line | State |
| --- | --- |
| Tag 0.60 (2018) | Runs on Python 2 and 3; `--first` crashes |
| Master (2020) | Fixes `--first`; Python 2 only |

Both print `v0.50` for `--version`. Header whitespace of the `--deamination` table differs between the two.

### Input handling

- Reads SAM text from stdin; requires the MD tag; never uses a FASTA.
- Skips reads without qualities and CIGARs containing H, P or N.
- Flags are ignored: secondary, supplementary and duplicate reads are scored.
- Reference is rebuilt from MD at read length, with gaps at inserted and soft-clipped positions. Positions are 0-based read indices from the 5' end, including clips and insertions.
- Quirks: reads with a deletion plus an insertion or soft clip are reconstructed shifted; `=` is not parsed; MD without `0` separators after deletions is misread (#5); an existing `DS:Z:` anywhere in the line, including the quality string, is reused (#9).

### PMD score

- Damage function: D(k) = p·(1 − p)^k + C, k the 0-based distance from the relevant end, p = 0.3, C = 0.01.
- Modern model: D = 0.001 at every position.
- Sequencing error: ε = 10^(−Q/10) / 3. Polymorphism: π = 0.001 in both models.
- P_match = (1 − D)(1 − ε)(1 − π) + D·ε·(1 − π) + ε·π·(1 − D); P_mismatch = 1 − P_match.
- Reference C: read T contributes P_mismatch at the distance from the 5' end, read C contributes P_match.
- Reference G, double-stranded only: read A contributes P_mismatch at the distance from the 3' end, read G contributes P_match.
- Score = ln(L_ancient / L_modern), as a product of probabilities followed by one logarithm.
- `--ss`: reference G is ignored and reference C gets an additional term using both distances.
- `--CpG`: only C followed by G and G preceded by C. `--UDGhalf`: as CpG plus the first and last base. `--noCpG` does not work for C in the score.
- Written as `DS:Z:` rounded to three decimals; the threshold test uses the unrounded value.

### Outputs

| Output | Layout |
| --- | --- |
| Filtered SAM | On stdout; header only with `--header` |
| `--deamination` | `z CT CA CG CC GA GT GC GG`; rows 0..range-1; five decimals; C columns indexed from the 5' end, G columns from the 3' end; denominators are the observations of that reference base |
| `--platypus` | `z` plus 64 columns: 16 pairs by 5', 3', CpG 5', CpG 3'; four decimals; frequencies only |
| `--first` | C>T rate at the first base with a binomial standard error |
| `--stats` | Counters on stderr |

### Options that do not work as intended upstream

`--adjustbaseq`, `--adjustbaseq_all`, `--maskterminaldeaminations`, `--basecomposition`, `--noCpG` (for C in the score), `--first` (tagged release). Section 8 says what each does.

### Open issues

#15 empty deamination table on a strobealign BAM; #14 and #8 `--first` crash; #13 Python 3 syntax warning; #12 plotting merged reads; #9 faulty `DS:Z:` matching; #7 broken pipe with `-n`; #6 Python 3 problems; #5 MD handling.

## 4. Feature comparison

| Feature | DamageProfiler 1.1 | mapDamage2 | PMDtools 0.60 |
| --- | --- | --- | --- |
| Misincorporation frequency table | Yes | 2.2.3 via R only | C at 5', G at 3' |
| All 12 substitutions | Yes | Yes, plus indels and clips | Frequencies only |
| Per-position counts | Yes, as floats | Yes | No |
| Length distribution by strand | Yes | Reference span; master adds insert size | No |
| Edit distance | Yes (table broken) | No | No |
| Base composition with reference flanks | No flanks | Yes | Slow and broken |
| Damage model estimation | No | Yes | No |
| Base-quality rescaling | No | Yes | Broken |
| PMD score and filtering | No | No | Yes |
| Terminal masking | No | No | Broken |
| CpG-restricted counting | No | No | Yes |
| UDG-aware modes | No | No | Yes |
| Single-stranded libraries | Cosmetic | Model only | Yes |
| Per-reference output | Yes, one pass each | 2.2.3 yes, memory-heavy | One contig |
| Per-library output | No | Master only | No |
| Paired-end logic | No | Partial | No |
| CRAM | Yes, with reference | Not documented | No |
| Works without a FASTA | Yes | No | Yes |
| JSON for MultiQC | Yes | No | No |
| Multithreading | No | No | No |

## 5. nf-core/eager

### Open issues

| # | Request | Tool |
| --- | --- | --- |
| 989 | PMDtools estimation options (range, read cap, platypus) lost in DSL2 | PMDtools |
| 1101 | Edit-distance plots for mapped reads | new |
| 181 | CRAM as working format; DamageProfiler 1.1 fails on CRAM 3.1 | several |
| 371 | AuthentiCT: deamination-based contamination for ssDNA; moved to 3.1 | AuthentiCT |
| 1087 | bamRefine: SNP-aware masking | bamRefine |
| PR 1233 | pmdshodh as PMD filtering alternative; deferred to 3.1 | pmdshodh |
| 1128 | Libraries of one sample differ in UDG treatment | pipeline |
| 1127 | Test BAM has header sequences missing from the FASTA | test data |
| 1279 | Map unmerged pairs as pairs | pipeline |

### Closed issues and their lessons

| # | Topic | Lesson |
| --- | --- | --- |
| 173, 545, 942 | Heap crashes on large references and billion-record BAMs | Memory must not depend on reference or read count |
| 1020, 1022 | No read cap; mapDamage added for its `-n` | Read cap and subsampling |
| 171, 434, 543 | No output files with zero mapped reads | Always write valid output |
| 336, 1147 | Y axis not fixed | Fixed-axis option |
| 583, 933, 934 | Rescaling needs mapDamage | Rescaling is required |
| 27, 512, 612, 805 | Trimming differs by UDG treatment and strandedness | Library-aware trimming |
| 36, 324, 567 | PMDtools Python and pipe failures | The `calmd`, Python, `samtools` pipe is fragile |
| 349 | `--platypus`, `--first`, `--CpG` | CpG-restricted damage is wanted |
| 844, 1029 | Reference masking before PMD scoring | Native BED mask |
| 468 | Damage per library | Per-library strata |
| 1179, 1218 | MultiQC module collision | mapDamage-format files opt-in, in a subdirectory |
| 1125 | Rescaling failed with an unelongated reference | Check reference lengths |

### How eager calls the tools

| Module (3.0 dev) | Command |
| --- | --- |
| `DAMAGEPROFILER` 1.1 | `damageprofiler -Xmx<mem> -i $bam -o $prefix/ -l 100 -t 25 -yaxis_dp_max 0.3 [-r $fasta] [-sf $specieslist]` |
| `MAPDAMAGE2` calculation | `mapDamage --no-stats -y <yaxis> [-n N --downsample-seed=1] [--single-stranded] -m <xaxis>` |
| `MAPDAMAGE2` rescale | `mapDamage --rescale --seq-length= [--rescale-length-3p=] [--rescale-length-5p=] [--single-stranded]` |
| `PMDTOOLS_FILTER` | `samtools calmd`, then `pmdtools --threshold T --header <--UDGminus, --UDGhalf or --UDGplus> [--ss]`, then `samtools view` |
| `BAMUTIL_TRIMBAM` | `bam trimBam in out -L l -R r [-c]` |

eager 2.5.3 runs DamageProfiler 0.4.9 with `-yaxis_damageplot`. Per-library metadata in 3.0: `strandedness` (single, double), `damage_treatment` (none, half, full).

The nf-core `damageprofiler` module takes `(meta, bam)`, `fasta`, `fai`, `specieslist`, emits the directory `${prefix}/`, and probes the version with `damageprofiler -v | sed 's/^DamageProfiler v//'`. nf-core/coproid also installs it.

## 6. Other tools

| Tool | Method | Language, licence | What it adds |
| --- | --- | --- | --- |
| pmdshodh | PMDtools 0.60 model; filter, score, damage, report; SAM/BAM/CRAM; JSON and HTML; PMDtools bug-compatibility flag | Rust (noodles), MIT, 0.4.3, alpha | The closest Rust neighbour; no rescaling, trimming, model fitting or per-reference output |
| bam2prof | Substitution profiles from MD; per-reference mode; CpG; early stop on convergence | C++, GPL-3.0, 1.1.3 | README claims 74.5 million reads in 3.6 minutes at 27 MB on one thread |
| PyDamage | Per-contig damage model against a null model, likelihood-ratio test, q-values, predicted accuracy; rescaling | Python, GPL-3.0, 1.0 | Per-reference significance for assemblies |
| metaDMG-cpp | Mismatch matrices global, per reference or per taxon; beta-binomial fit of amplitude, decay, background, dispersion; per-read PMD | C++, no licence found, 0.5.4 | Per-taxon damage; significance; multi-mapper weighting |
| ngsBriggs | Briggs parameters by maximum likelihood with confidence intervals; per-read posterior of being ancient using damage and length | C++, no licence found, 0.1.0 | Fast non-MCMC inference; per-read posterior |
| bamdam | Per-taxon metrics after LCA: damage, k-mer duplicity, complexity, identity | Python, MIT, 0.4.3 | Authentication metrics per taxon |
| AuthentiCT | Contamination from deamination patterns with an HMM, ssDNA non-UDG | Python, GPL-3.0, 1.0.1 | Contamination estimate without a reference panel |
| HOPS / MaltExtract | Per-taxon damage, edit distance and coverage from RMA6 | Java, GPL-3.0, unmaintained | Combined per-taxon authentication |
| ATLAS `PMD` | Empirical and exponential PMD patterns per read group | C++ | Output consumed by a genotyper |
| pmd-mask | Masks positions whose frequency in mapDamage's `misincorporation.txt` exceeds a threshold | Rust, GPL-3.0, 0.3.2 | Selective masking; depends on mapDamage's format |
| bamRefine | Masks only where a catalogued SNP could be a damage artefact | Python, BSD-3-Clause | SNP-aware masking |
| bamUtil trimBam | Masks or soft-clips N bases per end | C++, unmaintained, no CRAM | Baseline trimming behaviour |
| AMBER | Mismatch rate by read length, CpG split, lengths, coverage | Python | Spurious-mapping diagnostic |
| AdDeam | Clusters damage profiles | Python and C++, GPL-3.0 | Clustering many samples |
| schmutzi `contDeam` | Damage at one end conditional on the other | C++ | Conditional damage profile |
| gargammel | Simulator with Briggs parameters or mapDamage matrices; keeps the damaged and undamaged fragments | C++, GPL-3.0, 1.3.1 | Ground-truth test data; reads mapDamage's `misincorporation.txt` |

No Rust reimplementation of DamageProfiler or mapDamage was found on GitHub or crates.io.

## 7. Not verified

- What section 8 does not list of mapDamage and PMDtools is inferred from code, not from running them.
- The full texts of Skoglund 2014 and Briggs 2007 were not retrieved; the model formulas are from code. The DamageProfiler paper supplement was supplied on 2026-12-18 and is summarised in section 9.
- The smoother behind mapDamage's GAM for ν.
- mapDamage with CRAM input.
- PMDtools' licence; the licences of metaDMG-cpp, ngsBriggs, schmutzi and bamUtil (the GitHub API reports none).
- Performance figures of other tools are their own claims.
- ~~CRAM 3.1 coverage of the Rust HTS libraries.~~ Measured in M0-08: noodles and rust-htslib both decode every CRAM 3.0 and 3.1 file of the spike, see [the decision record](../decisions/0001-hts-library.md).
- nf-core/eager issue bodies were read truncated; #1279 by title only.
- rewrites.bio was read once on 2026-12-18 (page marked as updated 2026-06-16); its guidance is paraphrased in PLAN.md section 2.

## 8. Runtime verification

Findings confirmed by running the pinned original tool through `cargo xtask golden`. The case directory under `tests/golden/` holds the input, the tool's output and a provenance record. Started 2026-12-18; findings not listed here are still source-derived.

### Environment facts

| Fact | Value |
| --- | --- |
| DamageProfiler container | `quay.io/biocontainers/damageprofiler:1.1--hdfd78af_2`, the image the nf-core module uses |
| Jar inside it | `DamageProfiler-1.1-java11.jar`, sha256 `009a5d6a638f73ef9b7f9e3cf0182e184a176d8b9e9344d33a850f2b7945a126` |
| Java runtime inside it | OpenJDK 11.0.9.1 |
| mapDamage container | `mapdamage2:2.2.3--py312h4711d71_0`, Python 3.12.11, R 4.4.2 |
| PMDtools container | `pmdtools:0.60--hdfd78af_5`, Python 3.9.7; `--version` prints `v0.50` |

The Java runtime is older than JDK 19, so `Double.toString` in the target is the pre-19 algorithm, which does not always print the shortest digits that round-trip. Byte-identity therefore needs an emulation of that algorithm, not a shortest-digits formatter.

### DamageProfiler 1.1

| Finding | Result | Case |
| --- | --- | --- |
| `editDistance.txt` occurrences are all 0 | Confirmed: four rows of 0; the input has 24, 19, 11 and 6 reads at distance 0 to 3 | `damageprofiler/basic` |
| `misincorporation.txt` lacks a tab in three blocks | Confirmed: 30 fields in `3p +`, 29 in `3p -`, `5p +`, `5p -` | `damageprofiler/basic` |
| Summary statistics count each length once too often per strand | Confirmed: JSON has mean 49.3010, median 50.0, std 12.0146; the reads give 49.1833, 49.0, 12.1690; recomputing with one extra count per distinct length and strand reproduces the JSON values exactly | `damageprofiler/basic` |
| JSON top-level key order | Confirmed: `metadata, lendist_fw, dmg_5p, summary_stats, dmg_3p, lendist_rv` | `damageprofiler/basic` |
| `lendist_*` keys are in hash order, not ascending | Confirmed: order starts `32, 64, 35, 67, 68, 37` | `damageprofiler/basic` |
| Freq files end without a newline | Confirmed for `5pCtoT_freq.txt` and `3pGtoA_freq.txt`; the other tables end with one | `damageprofiler/basic` |
| Output is deterministic | Confirmed: a second run gives byte-identical stored files | `cargo xtask golden --check` |
| `-sslib` changes no number | Confirmed: all ten text files identical to the default run | `damageprofiler/sslib` |
| `-s` with one species writes to `<o>/<species>/` | Confirmed; `DamageProfiler.log` stays in `<o>/`; `dmgprof.json` equals the default run | `damageprofiler/species-single` |
| Zero usable reads crash | Confirmed: `NullPointerException` at `StartCalculations.java:208`, exit 1, only the log is written | `damageprofiler/only-merged-zero-reads` |
| Missing input file exits 0 | Confirmed, with "SAM/BAM file not found" on stderr | `damageprofiler/exit-missing-input` |
| Missing `-o` prints help and exits 0 | Confirmed | `damageprofiler/exit-no-output-arg` |
| Unknown option exits 1 | Confirmed; usage name is "User option parser" | `damageprofiler/exit-unknown-option` |
| `-v` prints `DamageProfiler v1.1` | Confirmed | `damageprofiler/version` |
| `-l` below 100 crashes when a read is longer | Confirmed for `-l 50` with reads up to 70 bases: exit 1, only the log is written | `damageprofiler/length-50` |
| `-t` above `-l` crashes | Confirmed for `-t 120`: exit 1, only the log is written | `damageprofiler/threshold-above-length` |
| `-l` above 100 | **Differs from the source reading.** Predicted: complete output with stale rows above 100. Observed for `-l 200`: exit 1 after writing 5 of the 19 files | `damageprofiler/length-200` |

### DamageProfiler 1.1: alignment handling

| Finding | Result | Case |
| --- | --- | --- |
| Length includes soft-clipped bases | Confirmed: `5S40M` reads are reported with length 45 | `damageprofiler/softclip` |
| Positions include soft-clipped bases | Confirmed: at 5' positions 1 to 5 only one of two forward reads has a reference base; from position 6 both do | `damageprofiler/softclip` |
| Soft-clipped bases count in read composition and in edit distance | Confirmed: composition has two bases at every position; the only edit distance is 5 for reads without mismatches | `damageprofiler/softclip` |
| Deletions are invisible | Confirmed: `10M2D30M` has length 40 and edit distance 0; every `X>-` column is 0 | `damageprofiler/indels` |
| `->T` insertions are never counted | Confirmed: with one inserted A, C, G and T per strand, `->A`, `->C` and `->G` are 1 and `->T` is 0 | `damageprofiler/indels` |
| Only the unmapped flag is filtered | Confirmed: secondary, QC-fail, duplicate, supplementary and both paired reads are used; only the unmapped read is missing | `damageprofiler/flags` |
| `-only_merged` keeps reads named `M_*` | Confirmed: lengths 40, 45, 50 are used; 55 and 60 are not | `damageprofiler/only-merged` |
| `Chr` column is empty with more than one reference | Confirmed; with one reference it holds the name | `damageprofiler/two-refs-default`, `damageprofiler/basic` |
| A file with a header and no reads, or with unmapped reads only | `NullPointerException` at `StartCalculations.java:208`, exit code 1, no file | `damageprofiler/header-only`, `damageprofiler/only-unmapped` |
| One read | Works, on either strand: all ten files, standard deviation `0.0` | `damageprofiler/single-read-forward`, `damageprofiler/single-read-reverse` |
| Reads shorter than `-t` | Works: positions that no read reaches have 0 in the count tables and `0.0` in the frequency tables and in `dmgprof.json` | `damageprofiler/short-reads` |
| The header gives a sequence another length than the FASTA has (issue 62) | No message, exit code 0. The files equal those of the run with matching lengths, with and without `MD` tags | `damageprofiler/reference-length-differs-md`, `damageprofiler/reference-length-differs-no-md` |
| `-s` and `-sf` together | `-sf` is used, `-s` ignored | `damageprofiler/species-file-and-list` |
| `-s a,b` | One directory per name; the order of the names changes no file | `damageprofiler/species-list` |
| Species names are matched whole | Confirmed: with references `ref1` and `ref10`, `-s ref1` counts the six reads on `ref1` only | `damageprofiler/species-name-is-prefix` |
| Lines of the `-sf` file are trimmed | Confirmed for spaces and a tab around the names | `damageprofiler/species-file-spaces` |
| A species without reads | No directory for it, exit code 0, and `No reads found for <name>` on standard error, where the name is always the first of the list (`specieslist[0]`), not the one without reads. An empty line in the `-sf` file is such a species. Without `-s` or `-sf` the same line throws the `NullPointerException` of the zero-read case, because there is no list | `damageprofiler/species-without-reads`, `damageprofiler/species-file-empty-line`, `damageprofiler/only-merged-zero-reads` |
| `-sf` writes one directory per species plus a summary PDF | Confirmed: `<o>/<species>/` for each, and `DamageProfiler.log` and `two_refs.sam_summary.pdf` in `<o>/` | `damageprofiler/species-file` |
| MD tags win over the reference | Confirmed: with MD tags present, adding `-r` changes no file | `damageprofiler/chrT-md`, `damageprofiler/chrT-md-and-reference` |
| Without MD tags the reference gives the same result | Confirmed: every file is identical to the MD-based run once the input file name in the headers is normalised | `damageprofiler/chrT-no-md-with-reference` |
| No MD tags and no reference exits 1 | Confirmed | `damageprofiler/chrT-no-md-no-reference` |
| `-r` needs a `.fai` index next to the FASTA | **New.** Without it: `FileNotFoundException`, exit 1, even when every read has an MD tag | `damageprofiler/reference-without-fai` |
| Reference names containing `ref` | **Worse than the source reading.** A name such as `ref1` crashes with `StringIndexOutOfBoundsException` in `FastACacher.getKeyName` as soon as `-r` is given, even when every read has an MD tag. A name of the form `gi\|…\|ref\|…\|` works with MD tags and ends in a `NullPointerException` at `DamageProfiler.java:186` without them | `damageprofiler/reference-name-contains-ref`, `damageprofiler/gi-name-md-and-reference`, `damageprofiler/gi-name-no-md-with-reference` |

### DamageProfiler 1.1: MD tags and reference lookup

Added with issue M1-02. The fixtures are written by `tests/fixtures/make_reference.py`; every read has its own length, so it can be found again in `lgdistribution.txt`.

| Finding | Result | Case |
| --- | --- | --- |
| An MD tag that describes more than the alignment is accepted | Confirmed: `36M` with `MD:Z:46` and `37M` with `MD:Z:37A5` are used, without a message | `damageprofiler/md-shapes` |
| A run of matches in MD may continue across an insertion or a skipped region | Confirmed: `10M2I26M` with `MD:Z:36` and `10M50N29M` with `MD:Z:39` are used | `damageprofiler/md-shapes` |
| A lowercase reference base in MD is kept in lowercase | Confirmed: the mismatch of `MD:Z:10c20` is missing from `C>A` at position 11, where the only count comes from another read, and it is in the edit distance | `damageprofiler/md-shapes` |
| The MD tag is believed over the real reference | Confirmed: a read identical to the reference with `MD:Z:5A42` gets a mismatch at position 6 | `damageprofiler/md-shapes` |
| Lowercase read bases in SAM text are folded to uppercase | Confirmed: a read written in lowercase enters read composition and its mismatch is counted | `damageprofiler/md-shapes` |
| `H`, `P`, `=`, `X` and `N` in the CIGAR | Confirmed: hard clips and pads are ignored, `=` and `X` are treated as `M`, a skipped region does not shift positions | `damageprofiler/md-shapes` |
| An MD tag that contradicts the CIGAR, no `-r` | **New.** The run ends at the first such read with "No MD tag defined. Please specify reference file …" and exit code 1; nothing is written | `damageprofiler/md-malformed-no-reference` |
| An MD tag that contradicts the CIGAR, with `-r` | **New.** The tag is recomputed from the reference and the read is used; the error stream names each read. Seen for a tag that is too short, one with an ambiguity code, a run of matches over a deletion, a deletion where the CIGAR has none, and a deletion longer than the CIGAR's | `damageprofiler/md-malformed-with-reference` |
| A read's length can be counted twice | **New.** With `10M2D10M2S` and `MD:Z:22`, htsjdk returns a pseudo-reference two characters longer than the read. The length is entered, the comparison then fails, the tag is recomputed and the length is entered again: `lgdistribution.txt` has 2 at length 22 for one read | `damageprofiler/md-run-over-deletion-clipped` |
| Without MD, a mismatch on a soft-masked reference base is not counted | **New.** htsjdk writes the reference character into the computed tag as it is, the pseudo-reference then holds a lowercase letter, and the counting code only knows uppercase. The mismatch stays in the edit distance. Matches on soft-masked bases are unaffected, because htsjdk compares without case | `damageprofiler/no-md-masked-reference` |
| Without MD, a mismatch or deletion on an ambiguity code skips the read | **New.** The reference has `R`: reads with `A` or `C` there, and a read with a deletion over it, are reported as "will be skipped"; a read with `R` itself is used, because equal codes match | `damageprofiler/no-md-masked-reference` |
| Without MD, `N` in the reference | Confirmed: read bases against `N` are mismatches that no substitution column counts; `N` against `N` is a match | `damageprofiler/no-md-masked-reference` |
| Without MD, a read past the end of its reference sequence is skipped | **New.** `40M` starting 20 bases before the end: the computed tag stops at the end ("Illegal MD pattern: 20") and the read is skipped | `damageprofiler/no-md-masked-reference` |

A `.` in a read cannot be told from `N` in any output file, so how htsjdk reads it was not determined.

### bamUtil 1.0.15

`trimBam`, run for M6-04.

| Finding | Result | Case |
| --- | --- | --- |
| Masking | Bases become `N` and qualities `!`; left and right change sides on the reverse strand; a read shorter than both lengths together is masked whole; unmapped reads too | `bamutil/mask`, `mask-apart`, `mask-long` |
| Clipping | Soft clips that are there count. A read without an aligned base left becomes unmapped, with mapping quality 0 and its old position | `bamutil/clip`, `clip-one-end` |
| The position after a clip that ends in an insertion | **New** (D-57). Not moved | `bamutil/clip-far` |
| Clipping with `=` or `X` | **New** (D-58). `FAIL_PARSE: Unknown operation found when parsing the Cigar`, exit code 255 | `bamutil/clip-equal` |
| Tags, mates and the header | Not changed, `MD` and `NM` included; no `@PG` line | `bamutil/clip` |
| Network | Asks a server for its latest version unless `--noPhoneHome` is given | the source |

### mapDamage 2.2.3

Run with `--no-stats`; the Bayesian step was run for M5 and rescaling for M6-03.

| Finding | Result | Case |
| --- | --- | --- |
| Rescaling | Confirmed as in section 2: positions without clipped bases, the 3' end in the middle of a read, pairs only if they face each other and by the 5' end of both reads | `mapdamage-rescale/shapes` |
| Rescaling of reads with skipped regions | **New** (D-52). The bases after the region are compared with those of the region, and other bases are rescaled | `mapdamage-rescale/skipped-regions` |
| Rescaling of a read past the end of its reference sequence, or with hard and soft clips at one end | **New** (D-53). A Python `TypeError` or `ValueError` ends the run | `beyond_end.sam` and `fields.sam`, not recorded |
| Output files and table headers | Confirmed as in section 2, including the header `Std\tLength\tOccurences ` with its trailing space and rows in first-seen order | `mapdamage/basic` |
| Counts are integers | Confirmed | `mapdamage/basic` |
| The freq files hold 15 significant digits | **New detail.** `0.307692307692308` where DamageProfiler prints `0.3076923076923077` for the same count ratio | `mapdamage/basic`, `damageprofiler/basic` |
| `dnacomp.txt` positions | Confirmed: 5' rows run from -10 to -1 (reference flank) and then from 1; 3' rows start at -70 | `mapdamage/basic` |
| What `dnacomp.txt` counts | Confirmed by running, against tables counted by `profile --emit mapdamage-2.2.3` with the rules of section 2: the read bases of the aligned part without soft clips, reverse-complemented for reverse reads, and the 10 reference bases next to the aligned part, also when the read is clipped, with the end of a skipped region as the end of the alignment. Only `A`, `C`, `G`, `T` are counted, lowercase as uppercase. 8 cases and 7 runs on real data with soft and hard clips, see [decision 0018](../decisions/0018-reference-flanks.md) | `mapdamage/softclip`, `mapdamage/skipped-regions`, `mapdamage/masked-reference` |
| Soft-clipped bases are excluded | Confirmed: length is 40 for `5S40M`, both reads count at position 1, and column `S` is 1 at positions 1 to 5 | `mapdamage/softclip` |
| Length is the reference span | Confirmed: 40 for reads with an insertion, 42 and 41 for reads with deletions of 2 and 1 | `mapdamage/indels` |
| Insertions and deletions are counted, including `->T` | Confirmed | `mapdamage/indels` |
| Secondary, QC-fail, duplicate and supplementary reads are dropped | Confirmed: only the plain read appears in the length table | `mapdamage/flags` |
| Paired reads are left out of the length table | Confirmed. They are counted in `misincorporation.txt`: all six mapped records on `ref1` in `pairs.sam`, mate unmapped included, are at position 1, and only the unpaired read has a length | `mapdamage/flags`, `mapdamage/pairs` |
| `-Q` masks bases below the threshold | Confirmed, with the comment line `# Bases with a Phred score < 20 were filtered out` | `mapdamage/qualities-q20` |
| A read without base qualities is counted unmasked under `-Q` | Confirmed: its bases are in the tables and its length in `lgdistribution.txt` | `mapdamage/qualities-q20-unscored` |
| Skipped regions (`N`) are not handled | Confirmed: the read bases after the region are compared with the reference bases at its start, which gives substitutions that are not in the read; the length is the span with the region | `mapdamage/skipped-regions` |
| A read past the end of its reference sequence | **New.** The run stops with `ValueError: invalid coordinates` from pysam in `get_around`, exit 1, and no table is written | `mapdamage/past-the-end` |
| How R writes the fractions of the freq files | **New.** `write.table` writes up to 15 significant digits, as few as give the number back, and decides how many in 80-bit arithmetic on x86-64; 16,888 fractions recorded with R 4.4.2, see [decision 0017](../decisions/0017-mapdamage-tables.md) | `r/number-formatting` |
| The steps of the damage model's likelihood | Confirmed for the counts, overhangs, nick frequencies and likelihood. **New:** the HKY85 matrix is transposed, and gam's smoother has a trace of 4.99974 instead of 5, see [decision 0026](../decisions/0026-briggs-likelihood.md) | `r/briggs-library`, `r/briggs-qualities-q20`, `r/briggs-simulated`, `r/briggs-two-refs` |
| `-n`, `--downsample` | Confirmed as read in `mapdamage/main.py`. A value below 1 keeps a read if the next number of Python's `random.Random(seed)` is below it, in the order of the file: 227 of 1,000 reads of `library.sam` for 0.25 and seed 1, as Python's generator gives. A value of 1 or more keeps that many reads, by reservoir sampling over the whole file, or all if there are fewer. Without `--downsample-seed` two runs chose different reads. The choice is made after secondary, supplementary, QC-fail, duplicate and unmapped reads are left out: `-n 3` on `flags.sam` gives the tables of all its three usable reads | none; run on 2026-12-29 from the locked environment of the benchmarks |

### PMDtools 0.60

| Finding | Result | Case |
| --- | --- | --- |
| `--version` prints `v0.50` | Confirmed | `pmdtools/version` |
| `--first` crashes in the packaged release | Confirmed: `NameError: name 'n' is not defined` at line 1074, exit 1 | `pmdtools/first` |
| `--deamination` header has a space after the first tab | Confirmed: `z\t CT\tCA…`, so Bioconda ships the tagged version | `pmdtools/deamination` |
| `--deamination` values have five decimals | **Refined.** Non-zero values are rounded to five decimals but not padded (`0.30769`, `0.5`, `0.25`); zero is written `0.00000`. Each row ends with a tab | `pmdtools/deamination` |
| `--platypus` has `z` plus 64 columns | Confirmed, with a trailing tab | `pmdtools/platypus` |
| `--printDS` prints four values per read | Confirmed; the separator is space, tab, space | `pmdtools/print-ds` |
| Reads are written only when a threshold is set | **New.** With `--header --writesamfield` alone only the header is printed; reads appear when `--threshold` is above -10000, `--upperthreshold` is below 1000000, or `--dry` is given | `pmdtools/scores` |
| The `DS` tag has up to three decimals | Confirmed: `DS:Z:1.14`, `DS:Z:-0.415`; not padded | `pmdtools/scores` |
| Soft-clipped reads and reads with indels are scored | Confirmed | `pmdtools/scores-softclip`, `pmdtools/scores-indels` |
| `--UDGhalf` counts CpG context and the first and last base | Confirmed for `--deamination`: a `C` when the next reference base is `G` or at the first base, a `G` when the reference base before it is `C` or at the last base. Row 0 equals that of plain `--deamination`, the other rows those of `--CpG`, on the fixture | `pmdtools/library-deamination-udghalf` |
| `--ss` and the `--deamination` table | **New.** `--ss` changes nothing in it: the 3' columns stay `G>A` from the 3' end. It is used for the score only | `pmdtools/library-deamination-ss` |
| `--platypus` and the 3' end | **New.** From the 3' end only a `G` after a `C` is in CpG context, so every `C` counted from the 3' end is in the columns outside CpG, and `CT_CpG_3` and `CC_CpG_3` are 0 | `pmdtools/library-platypus` |
| `--CpG` takes the context of a `C` from the read | **New** (D-27). The base after a reference `C` is read from the read, so a `C` in CpG context whose next read base shows `G>A` is not counted; `--UDGhalf` takes it from the reference. On two real files this is the whole difference between `--CpG`'s 5' `C>T` and a count with the reference context, see [decision 0019](../decisions/0019-library-and-treatment.md) | `pmdtools/library-slips-cpg`, `pmdtools/library-slips-udghalf` |
| The edges of a read with `--CpG` and `--UDGhalf` | **New** (D-28). The base before a `G` at the first base of a read is the read's last reference base, by Python's index -1, and a `C` at the last base is never counted | `pmdtools/library-slips-cpg`, `pmdtools/library-slips-udghalf` |
| Reads that combine a deletion with an insertion or a clip | **New** (D-29). The reference of such a read is rebuilt from a string of `MD` entries that holds the deleted bases too, while the read bases are counted without them: after a deletion of `n` bases each read base is paired with the entry `n` places before its own, and clips and insertions after the deletion are placed `n` bases later | `pmdtools/edges-deletion-and-clip-*` |
| CpG context next to an insertion or a deletion | **New** (D-30). The context comes from the rebuilt reference, where an insertion is a gap and a deletion is not there: a `C` before an insertion or before a deleted `G` is outside CpG context, and so is the `G` after an insertion or after a deleted `C` | `pmdtools/edges-indel-context-*` |
| Which reads are counted | **New** (D-31, D-33). Every read with an `MD` tag, whatever its flags: duplicates, secondary alignments and reads that failed QC too. Left out are reads without an `MD` tag, reads with `H`, `P` or `N` in the CIGAR (with the message `cigar found: … PMDtools only supports cigar operations M, I, S and D`) and reads with fewer than two base qualities | `pmdtools/edges-flags-*`, `pmdtools/edges-left-out-*` |
| Letters other than `A`, `C`, `G`, `T` | **New** (D-32). The reverse complement keeps `A`, `C`, `G`, `T`, `N`, `Y`, `R` and `-` and drops every other letter, so the bases of a reverse read after a `K` move up one place. A base `N` of the read or the reference is not counted | `pmdtools/edges-iupac`, `pmdtools/edges-iupac-n` |
| How Python writes the numbers | **New.** `str(round(x, 5))` and `str(round(x, 4))` round the exact value of the float with ties to the even digit (`round(0.015625, 5)` is `0.01562`), and `repr` gives the fewest digits that read back as the number, the even one of two equally near (79057/131072 is `0.6031570434570312`), in positional notation for decimal exponents from -4 to 15 and in scientific with two exponent digits otherwise (`7e-05`); 16,888 fractions recorded, see [decision 0020](../decisions/0020-pmdtools-files.md) | `python/number-formatting` |
| The score with `--ss`, `--CpG` and `--UDGhalf` | Confirmed as read from the source: `--ss` adds two terms for each reference `C`; with `--UDGhalf` it takes the first base in any context, not the last | `pmdtools/scores-ds-*`, `pmdtools/scores-ss-*` |
| `UDG` in the line | **New** (D-46). Without a treatment option, a read whose line has the text `UDG`, and not `noUDG`, is scored by the rules of `--EcoliCpG` for reference `C`, a read group `sample_UDG` included | `pmdtools/scores-ds-none` |
| `MD` tags without `0` separators | Confirmed: after a deletion the letters that follow are taken for deleted bases (D-48); two letters in a row are read as two substitutions | `pmdtools/scores-ds-none` |
| `--noCpG` | **Corrected.** `--deamination` leaves out `C` and `G` in CpG context as it should: on `library.sam` the first four rows are those of an independent count. The score leaves out only the `G`: a second test of `options.cpg` stands where `options.nocpg` was meant, and a `C` in CpG context gets the same score with and without the option | none; see below |
| `--adjustbaseq` | **Refined.** It changes only part of the bases: 432 of 1,079 `C>T` and `G>A` in `library.sam`. Of several `G>A` in a read only the last is adjusted, and a `C>T` only if a `G>A` follows it | none; see below |
| `--adjustbaseq_all`, `--maskterminalbases` | Confirmed to do nothing: no quality and no base of `library.sam` changes | none; see below |
| `--maskterminaldeaminations` | Confirmed that it masks at most one base of a read, see [decision 0048](../decisions/0048-migration-guides.md) | none; see below |
| `--basecomposition` | Confirmed: ends with a `TypeError` under Python 3, with and without `--refseq` | none; see below |

The cases without a recorded run were run on 2026-12-29 with PMDtools 0.60 from the locked environment of the benchmarks.

### Settled later

The points about DamageProfiler that were open here when M1 began are covered by recorded runs: lowercase `MD` bases above, CRAM input by `cargo xtask differential`, the order of the rows of `editDistance.txt` by D-19 in [deviations.md](../deviations.md), and the numbers of Java 11 by `java11/`.

## 9. The DamageProfiler paper's supplement

Source: Supplementary Information of Neukamm, Peltzer and Nieselt 2021 (doi:10.1093/bioinformatics/btab190), supplied by the repository owner on 2026-12-18. The file is not redistributed here. Everything below is from that document; accessions were then looked up at ENA, see [data/datasets.toml](../../data/datasets.toml).

### How correctness was evaluated (Supplementary Note 1)

- gargammel, Illumina HiSeq 2500 profile, 1 million fragments of 55 bases.
- Simulated damage: C to T at 18%, 11% and 7% on the first, second and third 5' position; G to A at the same rates on the last three 3' positions.
- Processing with EAGER: AdapterRemoval 2.2.1a with a minimum overlap of 10 for merging, bwa aln 0.7.17 with seed length 1024, minimum quality 25 and `-n 0.01`, duplicates removed with MarkDuplicates 2.15.0.
- Result: the expected pattern, and profiles "identical" to mapDamage 2.0. The comparison is a plot of both curves (Figure S3), not a comparison of numbers.

### Mapper comparison (Supplementary Note 2)

One sample, the Egyptian mummy JK2134 (Schuenemann et al. 2017), against the human mitochondrial genome NC_012920.1, mapped four ways:

```text
bowtie2 -x reference.fasta -U input.fq.gz -S output.sam --end-to-end --very-sensitive -p 8
bwa aln -t 8 -n 0.01 -l 1024 -o 2 -f output.sai input.fq.gz
bwa samse -r reference.fasta output.sai input.fq.gz -f output.sam
bwa mem -t 8 reference.fasta input.fq.gz > output.sam
minimap2 --MD --eqx -t 8 -ax sr reference.fasta input.fq.gz > aln.sam
```

Versions: bowtie2 2.3.4.1, bwa 0.7.17; none is given for minimap2. Afterwards unmapped records were removed, only reads with mapping quality above 25 kept, and duplicates removed. The bwa aln file held 30,064 mapped reads (Figure S1). DamageProfiler was run as

```text
java -jar DamageProfiler-1.0.jar -i input.bam -o output_folder -title 'JK2134 (mapper)' -yaxis_dp_max 0.4
```

Two things matter for this project. The version evaluated in the paper is **1.0**, not the 1.1 targeted here. And the minimap2 command uses `--eqx`, so files with `=` and `X` CIGAR operators were part of the published evaluation; the comparison was again by plot (Figure S4).

### Metagenomic example (Supplementary Note 3)

Shotgun data of a dental calculus sample, SRR957739 (Warinner et al. 2014), mapped with MALT against all complete bacterial, viral and archaeal genomes in GenBank as of May 2018: minimum identity 85%, minimum support 5, BlastN mode, semi-global alignment, top percent 1. Profiles were computed for a species list: NZ_CP012590.1, NC_021175.1, NC_009009.1, NZ_CP017039.1, NC_004350.2, NC_016630.1, NC_014363.1, NC_016610.1 "and other typical oral bacteria"; the figure legend also names *T. denticola* and *P. gingivalis*. The MALT database of that date cannot be rebuilt, so this run can be approximated but not repeated.

### Runtime comparison (Supplementary Note 4, Table S1)

- Machine: Ubuntu 18.04 LTS, 16 cores, 64 GB. The CPU model, the storage and the number of threads given to each tool are not stated.
- Tools: DamageProfiler, mapDamage 2.0, PMDtools. Exact versions of mapDamage and PMDtools are not stated.
- Scope: "reading the bam file, and calculating and plotting the damage patterns", the functionality the three tools share.
- Each figure is the mean of ten runs, in seconds.
- Mapping with EAGER as in Note 1, except Loschbour, for which an existing mapping file was used.
- PMDtools "did not work" for Motala12 and Loschbour.

| Sample (BioSample) | Publication | Reference | Coverage | BAM in MB | mapDamage | PMDtools | DamageProfiler | mapDamage / DP | PMDtools / DP |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| TU7 (SAMN11897366) | Gretzinger et al. 2019 | Cave bear mitochondrion NC_011112.1 | 70.9 | 0.7 | 3.3 | 49.8 | 2.0 | 1.7 | 24.9 |
| JK2134 (SAMEA4461508) | Schuenemann et al. 2017 | Human mitochondrion NC_012920.1 | 131.9 | 1.5 | 4.2 | 122.1 | 2.1 | 2.0 | 58.1 |
| Jorgen533 (SAMEA102120418) | Schuenemann et al. 2018 | *M. leprae* NC_002677.1 | 9.6 | 21.6 | 28.3 | 2,689.5 | 6.1 | 4.6 | 440.9 |
| Motala12 (SAMEA2697132) | Lazaridis et al. 2014 | GRCh37.p13 | 2.4 | 5,500.0 | 7,603.6 | failed | 803.7 | 9.5 | |
| Loschbour (SAMEA2697124) | Lazaridis et al. 2014 | GRCh37.p13 | 22.0 | 50,700.0 | 81,132.7 | failed | 8,410.2 | 9.6 | |

### What can and cannot be reproduced

Looked up at ENA on 2026-12-18:

| Sample | In the archive | Consequence |
| --- | --- | --- |
| TU7 | Raw paired reads, SRR9164693 | Has to be mapped again; the result will be close to the paper's file, not identical |
| JK2134 | A submitted BAM of 204,658 reads on the mitochondrial genome, and the reads derived from it (ERR1654402). No raw sequencing output | The paper's 30,064-read file cannot be rebuilt exactly. The submitted BAM is a useful test file in its own right: real soft clips and merged-read name prefixes |
| Jorgen533 | Four runs under the ENA alias G943: shotgun without UDG, shotgun with UDG (two runs), and an HLA capture | The paper does not say which runs were used |
| Motala12 | Submitted BAM, 7.26 GB, ERR577498 | Usable as it is, but larger than the paper's 5.5 GB file, which was mapped again with EAGER |
| Loschbour | Submitted BAM, 50,665,593,075 bytes, ERR577490 | Matches the paper's 50.7 GB; this is the one file that is very probably the same |
| Calculus | Raw reads, SRR957739 | The MALT database is gone; mapped against the listed species instead |

So the paper's benchmark can be repeated in design, on the same samples, but only Loschbour on what is probably the same file. Absolute times from the paper are not comparable with ours in any case: another machine, another operating system, DamageProfiler 1.0 instead of 1.1. The ratios between tools are.
