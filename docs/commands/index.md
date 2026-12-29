<!-- Written by `cargo xtask docs` from the program's help. Change the help, not this page. -->

# Commands

![`damageprofiler-rs --help` in a terminal](../images/help/damageprofiler-rs.svg)

| Command | What it does |
| --- | --- |
| [`profile`](profile.md) | Count damage patterns, fragment lengths, edit distances, identities and base composition |
| [`legacy`](legacy.md) | Run with the command line of the Java DamageProfiler 1.1 and write its output files. |
| [`report`](report.md) | Draw the plots and report.html again from the summary file of profile |
| [`fit`](fit.md) | Estimate the parameters of the damage model from the summary file of profile |
| [`score`](score.md) | Compute post-mortem damage (PMD) scores per read |
| [`rescale`](rescale.md) | Lower the base qualities of bases that may be damaged |
| [`trim`](trim.md) | Mask or soft-clip the ends of reads |

## Exit codes

| Code | Meaning |
| ---: | --- |
| 0 | Success, also if no read was counted |
| 1 | Wrong command line |
| 2 | Input that is missing, cannot be read or does not fit |
| 3 | Something that is not supported |
