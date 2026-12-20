# Deviations from the original tools

Every place where damageprofiler-rs behaves differently from an original tool is listed here, with an input that shows it. So far all entries, D-01 to D-20, concern DamageProfiler 1.1, the Java tool.

There are three ways to run the counting that DamageProfiler does:

| Command | What it writes |
| --- | --- |
| `damageprofiler-rs legacy` | The files of DamageProfiler 1.1, byte for byte, defects included. `diff -r` against the Java tool's output folder shows no difference in the nine text files and `dmgprof.json`. The eight plot files have the Java tool's names and numbers, drawn by this tool (below). |
| `damageprofiler-rs legacy --compat fixed` | The same files with the defects of the Java tool's *writers* corrected (D-01, D-02, D-03, D-19). What is counted is unchanged, so every other file stays identical. |
| `damageprofiler-rs profile` | This tool's own tables, with its own rules for positions, filters and reference bases. |

The cases named in the last column are under `tests/golden/damageprofiler/` unless they start with `java11/`. Each holds the command that was run and the output of the Java tool, recorded from the container pinned in `reference-tools/manifest.toml`. `cargo xtask golden --check` runs them again.

## Defects of the writers

These are corrected by `legacy --compat fixed` and do not exist in `profile`.

| ID | DamageProfiler 1.1 | `legacy` | `legacy --compat fixed` and `profile` | Shown by |
| --- | --- | --- | --- | --- |
| D-01 | `editDistance.txt` has 0 occurrences for every distance, and its rows are in the order of a Java hash map. | Reproduced. | The number of reads per distance, in ascending order. | `basic`: four rows of 0 for 24, 19, 11 and 6 reads |
| D-02 | `misincorporation.txt` lacks the tab between the columns `G>T` and `A>-` in three of its four blocks, so those rows have 29 fields under 30 column names. | Reproduced. | 30 fields in every row. `profile` writes `counts.tsv` instead. | `basic` |
| D-03 | Mean, median and standard deviation of the read lengths in `dmgprof.json` are computed with every length counted once too often per strand, and summed in the order of Java hash maps. MultiQC shows these numbers. | Reproduced to the last digit; see D-19 for the one limit. | The statistics of the read lengths: mean, median, and standard deviation with n − 1 in the denominator. | `basic`; `java11/length-statistics` |
| D-19 | The order of Java hash maps shows in the output: in the last digits of mean and standard deviation, in the order of the rows of `editDistance.txt` and of the lengths in `dmgprof.json`. It depends on which read length comes first in the input. | Reproduced. The exception: when nine or more keys share one slot of a table with 64 or more slots, Java keeps them in a tree, and its order is not reproduced. Mean and standard deviation can then differ from the Java tool's in their last digits; a warning says so. Read lengths below 65,536 that span fewer than 512 values on a strand cannot form such a slot. | Sorted output; statistics that do not depend on the order of the reads. | `java11/length-statistics`, `java11/edit-distance-order`, `java11/edit-distance-order-large` (up to 2,147,483,647 reads) |

## What is counted

`legacy` counts as the Java tool does, with and without `--compat fixed`. `profile` does not.

| ID | DamageProfiler 1.1 and `legacy` | `profile` | Shown by |
| --- | --- | --- | --- |
| D-05 | Inserted `T` is never counted (the `->T` column stays 0), and at the 5' end inserted `C`, `G` and `T` of reverse-strand reads are left out of the insertion frequency. | Every inserted base is counted: reference `-`, read base. | `indels` |
| D-06 | Deleted bases are never counted. | Every deleted base is counted: reference base, read `-`. A deletion has the position of the read base that follows it, seen from the 5' end. | `indels` |
| D-07 | Soft-clipped bases are treated as aligned bases: they are in the base composition, and each counts as a mismatch in the edit distance. | Clipped bases belong to the molecule, so they shift the positions of the bases after them and count towards its length, but they are in no table. The edit distance is mismatches plus inserted plus deleted bases. | `softclip`: edit distance 5 for four reads without mismatches |
| D-08 | Only unmapped reads are left out. | Unmapped, secondary, supplementary, QC-fail and duplicate reads are left out, and the summary file says how many of each. | `flags` |
| D-09 | `DNA_comp_genome.txt` is computed from the reference bases under the reads, not from the genome. | Not written. Genome composition comes with reference flanks (M4). | `basic` |
| D-10 | `-sslib` changes the plots only; no number depends on it. | No such option yet. Library type will change the counting (M4). | `sslib`: every text file equals that of `basic` |
| D-04 | `-l` is reset to 100 after the first read: counts are always kept for 100 positions, and `-l 50` and `-l 200` both end with exit code 1 and incomplete output. | `--window` sets the number of positions. `legacy` accepts `-l 100` only, and `-t` from 1 to 100. | `length-50`, `length-200`, `threshold-above-length` |

## Reference bases

| ID | DamageProfiler 1.1 | `legacy` | `profile` | Shown by |
| --- | --- | --- | --- | --- |
| D-17 | A read whose `MD` tag contradicts its CIGAR or sequence: without `-r` the run ends with exit code 1 at that read. With `-r` the tag is computed from the reference; in one arrangement (a run of matches over a deletion, in a read that ends in a soft clip) the read's length is then counted twice. | Without `-r` the run ends with exit code 2 and names the read. With `-r` as the Java tool, except that no read is counted twice. | Without a reference the read is skipped and named, and the summary file counts it under `md_unusable`. With one, its bases come from the reference and it is counted once. | `md-malformed-no-reference`, `md-malformed-with-reference`, `md-run-over-deletion-clipped` |
| D-18 | Reads without `MD` tag, reference given: a mismatch on a lowercase reference base is left out of the substitution counts but stays in the edit distance. A read with a mismatch or deletion on an ambiguity code, or one that runs past the end of its reference sequence, is skipped with a message. | Reproduced. | Reference bases are folded to uppercase. Ambiguity codes are counted as `N` and such reads are kept. A read past the end of its sequence is skipped and named, and counted under `past_reference_end`. | `no-md-masked-reference`, `all-reads-skipped` |
| D-15 | With `-r`, a reference name that contains `ref` makes the run fail (`ref1`), or end in a `NullPointerException` for names of the form `gi\|…\|ref\|…\|` on reads without `MD` tags. | Names are used as written; the files are written. | As `legacy`. | `reference-name-contains-ref`, `gi-name-no-md-with-reference` |
| D-16 | `-r` fails unless a `.fai` file lies next to the FASTA, even when every read has an `MD` tag. | The index is used when it is there and built in memory when not. | As `legacy`. | `reference-without-fai` |
| D-20 | The reference given with `-r` is not compared with the header of the input (upstream issue 62). When a sequence has another length in the FASTA than in the header, the run goes on without a message; reads without `MD` tag get their bases from that FASTA. | The same files, and a warning that names the sequence and both lengths. A warning also when the FASTA has none of the header's sequences. | Exit code 2: a reference of another length is another reference. The same when the FASTA has none of the header's sequences. When it has some of them, a note says how many are missing; reads on those need an `MD` tag. | `reference-length-differs-md`, `reference-length-differs-no-md` |

In `profile`, a read without any `MD` tag when no reference was given ends the run with exit code 2. That is a property of the file and not of one read, and the remedy is `-r`.

With `MD` tags, `profile` does not know the reference bases next to an alignment, so a `C` or `G` at its edge is of `unknown` CpG context. With `-r` and reads without tags, the context is known there. The counts themselves are the same.

## Errors, empty input, exit codes

| ID | DamageProfiler 1.1 | `legacy` and `profile` | Shown by |
| --- | --- | --- | --- |
| D-11 | A missing input file gives exit code 0. No read to count gives a `NullPointerException` and no output. When every read is skipped for want of reference bases, eight files are written, `dmgprof.json` and `editDistance.txt` are missing, and the exit code is 1. With `-s` or `-sf`, a name without reads gets no folder and the run goes on with a message, which gives the first name of the list whichever name it was. | A missing or unreadable input is exit code 2, and so is a file without a single byte, which samtools refuses too. Without reads to count (a header and nothing else, only unmapped reads, no read that passes the filters) all files are written, with zeros or without rows, and the exit code is 0; a warning says that nothing was counted. In `legacy` the two tables of `DNA_comp_genome.txt` hold `NaN` then, as they do in the Java tool's own file when every read is skipped. With `-s` or `-sf`, `legacy` writes such files for a name without reads as well. | `exit-missing-input`, `header-only`, `only-unmapped`, `only-merged-zero-reads`, `all-reads-skipped`, `species-without-reads` |
| D-12 | The input type is taken from the file extension, and standard input cannot be read. | SAM, BAM and CRAM are told apart by content, whatever the file is called. SAM text compressed with `bgzip` is read too. `profile -i -` reads standard input; `legacy` takes a file, as the Java tool does. A file that is something else (FASTA, FASTQ, gzip that is not BAM, arbitrary bytes), a file that ends inside its header or inside a record, and a read on a sequence that the header does not list are errors with exit code 2 that say what was found. A CRAM file of a version other than 3.0 and 3.1 is exit code 3. The Java tool reads CRAM 3.0; on a CRAM 3.1 file of samtools 1.25 it ends with `Invalid SAM/BAM file. Please check your file.` and exit code 255, where this tool reads the file. A BAM file without its closing block, a CRAM file without its closing container and a SAM file without a final line feed are read with a warning that the file was probably cut off, as samtools does for BAM and CRAM. | tests in `crates/damageprofiler-rs/tests/input.rs` and `cram.rs`; no recorded run of the Java tool. For CRAM 3.1 it was run by hand from the pinned container on 2026-12-19 |
| D-13 | The 3' plot shows the curves of insertions and deletions mirrored. | Every curve of the 3' plot of `legacy` has position 1 at its right edge. `profile` does not draw insertions and deletions. | `damage_curves_are_the_frequency_tables` in `crates/damageprofiler-rs/tests/legacy_plots.rs`, on `indels.sam` |
| D-14 | The log has numbers in the format of the JVM's locale and a percentage of used reads that is inverted. | No log file is written. The summary of the run goes to standard error. | none yet |

DamageProfiler 1.1 keeps a value for every read in memory, and a Java list ends at 2,147,483,647 elements. No run of the Java tool on more reads than that was made for this project, so there is no numbered entry and no recorded case for it. `legacy` and `profile` have no such limit: for 2,147,510,185 reads they write the counts of a 17,141st of the input times 17,141 ([tests/scale/record.md](../tests/scale/record.md)). Where the output of the Java tool depends on the number of reads, which is the order of the rows of `editDistance.txt` (D-19), `legacy` goes on as the Java runtime does for the largest number it can hold.

`legacy` also differs from the Java tool in what it does not write: `DamageProfiler.log`, and with several species the summary PDF, which M3-06 replaces. Its plot files have the names of the Java tool's and show the same numbers, drawn in this tool's style ([decision record](decisions/0011-legacy-plots.md)): a column per length and per edit distance where the Java tool has histogram bins; pages the size of the plot instead of A4; with `-yaxis_dp_max` an axis that ends at the value given, where the Java tool adds 0.015. `-color_*` takes hexadecimal codes, which the Java tool's help asks for, and the colour names of CSS; other forms that JavaFX reads, such as `rgb()`, `hsl()`, `0x` codes and codes with transparency, are an error with exit code 1. Its `-v` prints the version of damageprofiler-rs and names DamageProfiler 1.1 as the reproduced version. Its exit codes are 1 for an error on the command line and 2 for an error in the input; the Java tool exits with 0 when the input file or the `-o` option is missing, and with 1 for an unknown option and when it fails on a read.
