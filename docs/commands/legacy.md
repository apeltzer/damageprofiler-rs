<!-- Written by `cargo xtask docs` from the program's help. Change the help, not this page. -->

# `legacy`

Run with the command line of the Java DamageProfiler 1.1 and write its output files.

[Differences from DamageProfiler 1.1](../deviations.md)

```text
Usage: damageprofiler-rs legacy -i <INPUT> -o <OUTPUT> [OPTIONS]

Options:
  -i <INPUT>          REQUIRED. The input SAM, BAM or CRAM file.
  -o <OUTPUT>         REQUIRED. The output folder. It is created if it does not exist.
  -r <REFERENCE>      The reference (FASTA). Needed for CRAM input and for reads
                      without an MD tag.
  -t <THRESHOLD>      Number of positions in the frequency tables and in dmgprof.json,
                      1 to 100. Default: 25
  -s <SPECIES>        Reference sequence names, separated by commas. One set of files
                      per name is written to <OUTPUT>/<name>/, from the reads on it.
                      With more than one name, <INPUT>_summary.pdf sums them up.
  -sf <SPECIES FILE>  File with one reference sequence name per line. Wins over -s.
  -l <LENGTH>         Number of positions counted from each end. Only 100 is accepted:
                      DamageProfiler 1.1 fails for any other value.
  -only_merged        Use only reads whose name starts with 'M_'.
  -sslib              Single-stranded library: the G>A line of the damage plots is drawn
                      thin. No number changes.
  -title <TITLE>      Title of the plots. Default: the input file name without its
                      extension.
  -yaxis_dp_max <MAX_VALUE>
                      Top of the frequency axis of the damage plots. 0 fits it to the
                      frequencies. Default: 0.4
  -color_c_t <COLOR>, -color_g_a <COLOR>, -color_insertions <COLOR>,
  -color_deletions <COLOR>, -color_other <COLOR>
                      Colours of the lines of the damage plots, as a hexadecimal code
                      (#ff0000, ff0000 or #f00) or a name (red). Defaults: red, blue,
                      #ff00ff, green, grey.
  --compat <MODE>     dp-1.1 (default): files identical to the Java tool's, defects
                      included. fixed: the same files with three defects corrected:
                      read counts in editDistance.txt, the missing tab in
                      misincorporation.txt, and mean, median and standard deviation
                      in dmgprof.json. Not an option of DamageProfiler 1.1.
  --threads <N>       Threads to work with. Default: 1. The files are the same for any
                      number. Not an option of DamageProfiler 1.1.
  -Xm..., -XX..., -D...
                      Options of the Java runtime, such as -Xmx4g. Ignored.
  -h, --help          Show this help.
  -v, --version       Show the version.

Written are the nine text files and dmgprof.json of DamageProfiler 1.1, identical to the
Java tool's, including its known defects, and its plots under the same names, as SVG and
PDF files drawn by this tool. Not written: the log.
```
