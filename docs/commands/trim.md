<!-- Written by `cargo xtask docs` from the program's help. Change the help, not this page. -->

# `trim`

Mask or soft-clip the ends of reads.

[What it writes](../trim-output.md) · Tutorial: [UDG and single-stranded libraries](../tutorials/library-types.md)

```text
damageprofiler-rs trim [OPTIONS] --input <FILE> --output <FILE>
```

## Options

| Option | Meaning | Default |
| --- | --- | --- |
| `-i, --input <FILE>` | Alignments to trim: a SAM, BAM or CRAM file, or - for standard input |  |
| `-o, --output <FILE>` | File for the reads, or - for standard output. SAM, BAM or CRAM by the end of its name |  |
| `--output-format <FORMAT>` | Format of `--output`, whatever its name; BAM on standard output unless given<br>Possible values: `sam`, `bam`, `cram` |  |
| `-r, --reference <FASTA>` | Reference the reads were aligned to, as FASTA. Needed for CRAM, and for `--only-damage` with reads without an MD tag |  |
| `--length-5p <N>` | Bases to trim at the 5' end |  |
| `--length-3p <N>` | Bases to trim at the 3' end |  |
| `--profile <FILE>` | Trim as far as this file, damageprofiler-rs.json of `profile`, shows damage above `--max-frequency` at each end |  |
| `--max-frequency <FREQUENCY>` | How much damage may be left: trimming ends before the first position whose frequency of damage in `--profile` is this or less | `0.01` |
| `--library <TYPE>` | Which strands the library was built from. Damage is C>T at both ends of a single-stranded library, and G>A at the 3' end of a double-stranded one. That of `--profile` unless given, else ds<br>`ds`: Double-stranded: damage shows as C>T at the 5' end and G>A at the 3' end<br>`ss`: Single-stranded: damage shows as C>T at both ends |  |
| `--treatment <UDG>` | Treatment with uracil-DNA glycosylase (UDG). Without other lengths, 10 bases are trimmed at each end after none and 2 after half; full leaves no ends to trim. That of `--profile` unless given, else none<br>`none`: Not treated: every C keeps its damage<br>`half`: UDG-half: Cs in CpG context keep their damage, and the first and the last base in any context<br>`full`: Full UDG: only Cs in CpG context keep their damage |  |
| `--soft-clip` | Soft-clip the bases instead of masking them. The positions of reads change, so the output has to be sorted again |  |
| `--only-damage` | Mask only bases that damage can have changed: those aligned to a C at the 5' end, and to a G, or a C with `--library` ss, at the 3' end; after UDG only those that keep their damage |  |
| `--compat <TOOL>` | Trim by the rules of another tool<br>`bamutil-1.0.15`: trimBam of bamUtil 1.0.15. Hard-clipped bases do not count, both ends of every read are trimmed, unmapped reads are masked too, and the MD and NM tags stay as they were |  |
| `-@, --threads <N>` | Threads to work with. The output is the same for any number | `1` |
| `-h, --help` | Print help (see a summary with '-h') |  |

How many bases to trim comes from `--length-5p` and `--length-3p`, else from `--profile`, else from `--treatment`. One of them is needed.

## In a terminal

`-h` shows this summary, `--help` the full text above.

![`damageprofiler-rs trim -h` in a terminal](../images/help/trim.svg)
