<!-- Written by `cargo xtask docs` from the program's help. Change the help, not this page. -->

# `profile`

Count damage patterns, fragment lengths, edit distances, identities and base composition.

[What it writes](../profile-output.md) · Tutorials: [a single genome](../tutorials/single-genome.md), [many references](../tutorials/many-references.md), [UDG and single-stranded libraries](../tutorials/library-types.md)

```text
damageprofiler-rs profile [OPTIONS] --input <FILE> --outdir <DIR>
```

## Options

| Option | Meaning | Default |
| --- | --- | --- |
| `-i, --input <FILE>` | Alignments to profile: a SAM, BAM or CRAM file, or - for standard input |  |
| `-o, --outdir <DIR>` | Directory for the output files; it is created if it does not exist |  |
| `-r, --reference <FASTA>` | Reference the reads were aligned to, as FASTA. Needed for CRAM input and for reads without an MD tag |  |
| `--window <N>` | Number of positions to count from each end of the molecule | `25` |
| `--around <N>` | Number of reference bases to count next to each end of the molecule, 0 for none. Needs `--reference`; 10 with it unless given |  |
| `--library <TYPE>` | Kind of library, which says which substitution shows damage at the 3' end in the summary file and the report<br>`ds`: Double-stranded: damage shows as C>T at the 5' end and G>A at the 3' end<br>`ss`: Single-stranded: damage shows as C>T at both ends | `ds` |
| `--treatment <UDG>` | Treatment of the library with UDG, which says which reference Cs keep their damage in the summary file and the report<br>`none`: Not treated: every C keeps its damage<br>`half`: UDG-half: Cs in CpG context keep their damage, and the first and the last base in any context<br>`full`: Full UDG: only Cs in CpG context keep their damage | `none` |
| `--pairs <AS>` | How the two reads of a pair that were not merged are counted: as the two ends of their fragment, with its template length, or each as a molecule of its own<br>`fragments`: The first read is the 5' end of the fragment and the last read its 3' end, and the template length of a proper pair its length<br>`reads`: Each read is a molecule with two ends and its own length, as DamageProfiler counts it | `fragments` |
| `--by <KEYS>` | Count the reads per group as well as all together. One or more of reference, sample, library, read-group, separated by commas |  |
| `--min-reads-per-stratum <N>` | Fewest reads a group needs to get rows in the tables. Smaller groups are still counted and listed in strata.tsv | `1` |
| `--references <NAMES>` | Count only the reads on these reference sequences: their names, separated by commas |  |
| `--references-file <FILE>` | Count only the reads on the reference sequences named in this file, one name on a line |  |
| `--regions <BED>` | Count only the reads that overlap a region of this BED file |  |
| `--mask-bed <BED>` | Take the reference bases at the positions of this BED file as N, as if the reference were masked there: they count as no substitution, and a C or G beside them has no known context. The edit distances are those against the reference as it is |  |
| `--no-index` | Read the whole input also when `--references` or `--regions` is given and the input has an index. The counts are the same; a run takes longer |  |
| `--subsample <FRACTION>` | Count only a random share of the reads, a fraction above 0 and at most 1. Reads are chosen by their names and `--seed`, the two reads of a pair together |  |
| `--seed <N>` | Seed for `--subsample`. The same seed chooses the same reads; another seed chooses others | `0` |
| `--max-reads <N>` | Stop when this many reads have been counted. The rest of the input is not read |  |
| `--exclude-flags <FLAGS>` | Leave out reads with any of these flags: a number such as 0xf04, or names separated by commas, such as secondary,duplicate. Unmapped reads are always left out | `unmapped,secondary,supplementary, qc_fail,duplicate` |
| `--require-flags <FLAGS>` | Leave out reads without all of these flags, given as for `--exclude-flags` |  |
| `--min-mapq <Q>` | Leave out reads with a lower mapping quality. Reads whose mapping quality is not available (255) are kept | `0` |
| `--only-merged` | Count only merged reads: those whose names begin with M\_ or MT\_, as AdapterRemoval names them |  |
| `--min-length <N>` | Leave out molecules shorter than this, in bases with those clipped off |  |
| `--max-length <N>` | Leave out molecules longer than this |  |
| `--min-baseq <Q>` | Do not count read bases of a lower base quality, nor the reference bases they are aligned to. Reads without base qualities are left out | `0` |
| `-@, --threads <N>` | Threads to work with. The output is the same for any number | `1` |
| `--no-plots` | Write no plots into plots/ |  |
| `--no-report` | Write no report.html |  |
| `--plot-positions <N>` | Positions from each end in the damage plot, at most `--window`. 25, or the window if it is smaller, unless given |  |
| `--ymax <FREQUENCY>` | Top of the frequency axis of the damage plot, to give plots of several samples the same scale: above 0 and at most 1. Chosen from the data unless given |  |
| `--title <TEXT>` | Title of the plots and the report; the name of the input file unless given |  |
| `--emit <FORMAT>` | Write the files of another tool too, in its layout, under compat/. Formats separated by commas, or the option given again<br>`mapdamage-2.2.3`: misincorporation.txt, dnacomp.txt (with `--reference`), lgdistribution.txt, 5pCtoT\_freq.txt and 3pGtoA\_freq.txt of mapDamage 2.2.3, in compat/mapdamage/results\_&lt;input name>/<br>`pmdtools-0.60`: deamination.txt, platypus.txt and first.txt of PMDtools 0.60, as its `--deamination`, `--platypus` and `--first` write them, with the treatment of `--treatment`, in compat/pmdtools/ |  |
| `-h, --help` | Print help (see a summary with '-h') |  |

## Scores in the same pass

| Option | Meaning | Default |
| --- | --- | --- |
| `--score-output <FILE>` | File for all reads with their PMD scores in the tag DS, as the command score writes them, or - for standard output. SAM, BAM or CRAM by the end of its name |  |
| `--score-table <TSV>` | File for a table with the PMD score of every read, as the command score writes it, or - for standard output |  |
| `--score-output-format <FORMAT>` | Format of `--score-output`, whatever its name; BAM on standard output unless given<br>Possible values: `sam`, `bam`, `cram` |  |
| `--score-threshold <SCORE>` | Write only reads with this score or a higher one to `--score-output` |  |
| `--score-upper-threshold <SCORE>` | Write only reads with a lower score than this to `--score-output` |  |
| `--score-no-tag` | Do not add the tag DS to the reads of `--score-output` |  |

## In a terminal

`-h` shows this summary, `--help` the full text above.

![`damageprofiler-rs profile -h` in a terminal](../images/help/profile.svg)
