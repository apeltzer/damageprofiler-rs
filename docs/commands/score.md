<!-- Written by `cargo xtask docs` from the program's help. Change the help, not this page. -->

# `score`

Compute post-mortem damage (PMD) scores per read.

[What it writes](../score-output.md) · Tutorial: [finding ancient reads](../tutorials/pmd-filtering.md)

```text
damageprofiler-rs score [OPTIONS] --input <FILE>
```

## Options

| Option | Meaning | Default |
| --- | --- | --- |
| `-i, --input <FILE>` | Alignments to score: a SAM, BAM or CRAM file, or - for standard input |  |
| `-o, --output <FILE>` | File for the reads with their scores in the tag DS, or - for standard output. SAM, BAM or CRAM by the end of its name |  |
| `--table <TSV>` | File for a table with the score of every read, or - for standard output |  |
| `--output-format <FORMAT>` | Format of `--output`, whatever its name; BAM on standard output unless given<br>Possible values: `sam`, `bam`, `cram` |  |
| `-r, --reference <FASTA>` | Reference the reads were aligned to, as FASTA. Needed for CRAM and for reads without an MD tag |  |
| `-t, --threshold <SCORE>` | Write only reads with this score or a higher one to `--output` |  |
| `--upper-threshold <SCORE>` | Write only reads with a lower score than this to `--output` |  |
| `--no-tag` | Do not add the tag DS |  |
| `--library <TYPE>` | Kind of library, which says where damage shows<br>`ds`: Double-stranded: damage shows as C>T at the 5' end and G>A at the 3' end<br>`ss`: Single-stranded: damage shows as C>T at both ends | `ds` |
| `--treatment <UDG>` | Treatment of the library with UDG, which says which reference Cs keep their damage<br>`none`: Not treated: every C keeps its damage<br>`half`: UDG-half: Cs in CpG context keep their damage, and the first and the last base in any context<br>`full`: Full UDG: only Cs in CpG context keep their damage | `none` |
| `--min-baseq <Q>` | Leave bases of a lower base quality out of the score | `0` |
| `--compat <TOOL>` | Give the scores of another tool, its slips included<br>`pmdtools-0.60`: PMDtools 0.60. The reference bases come from the MD tags alone |  |
| `-@, --threads <N>` | Threads to work with. The output is the same for any number | `1` |
| `-h, --help` | Print help (see a summary with '-h') |  |

## In a terminal

`-h` shows this summary, `--help` the full text above.

![`damageprofiler-rs score -h` in a terminal](../images/help/score.svg)
