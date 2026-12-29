<!-- Written by `cargo xtask docs` from the program's help. Change the help, not this page. -->

# `rescale`

Lower the base qualities of bases that may be damaged.

[What it writes](../rescale-output.md) · Tutorial: [rescaling base qualities](../tutorials/rescaling.md)

```text
damageprofiler-rs rescale [OPTIONS] --input <FILE> --output <FILE> --correction <FILE>
```

## Options

| Option | Meaning | Default |
| --- | --- | --- |
| `-i, --input <FILE>` | Alignments to rescale: a SAM, BAM or CRAM file, or - for standard input |  |
| `-o, --output <FILE>` | File for the reads, or - for standard output. SAM, BAM or CRAM by the end of its name |  |
| `--correction <FILE>` | How likely a substitution is damage at each position: correction.tsv of `fit --mcmc`, or Stats\_out\_MCMC\_correct\_prob.csv of mapDamage |  |
| `--output-format <FORMAT>` | Format of `--output`, whatever its name; BAM on standard output unless given<br>Possible values: `sam`, `bam`, `cram` |  |
| `-r, --reference <FASTA>` | Reference the reads were aligned to, as FASTA. Needed for CRAM and for reads without an MD tag |  |
| `--length-5p <N>` | Rescale only this many bases at the 5' end; all that are in `--correction` unless given |  |
| `--length-3p <N>` | Rescale only this many bases at the 3' end; all that are in `--correction` unless given |  |
| `--compat <TOOL>` | Find the position of a base in its molecule by the rules of another tool<br>`mapdamage-2.2.3`: mapDamage 2.2.3. Clipped bases do not count, and of pairs only those whose reads face each other are rescaled, from the 5' end of each read |  |
| `-@, --threads <N>` | Threads to work with. The output is the same for any number | `1` |
| `-h, --help` | Print help (see a summary with '-h') |  |

## In a terminal

`-h` shows this summary, `--help` the full text above.

![`damageprofiler-rs rescale -h` in a terminal](../images/help/rescale.svg)
