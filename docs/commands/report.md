<!-- Written by `cargo xtask docs` from the program's help. Change the help, not this page. -->

# `report`

Draw the plots and report.html again from the summary file of profile.

[What it draws](../profile-output.md#drawing-again-report)

```text
damageprofiler-rs report [OPTIONS] --input <FILE> --outdir <DIR>
```

## Options

| Option | Meaning | Default |
| --- | --- | --- |
| `-i, --input <FILE>` | The summary file of a run of profile, damageprofiler-rs.json, or - for standard input |  |
| `-o, --outdir <DIR>` | Directory for the plots and the report; it is created if it does not exist |  |
| `--no-plots` | Write no plots into plots/ |  |
| `--no-report` | Write no report.html |  |
| `--plot-positions <N>` | Positions from each end in the damage plot, at most the window of the run. 25, or the window if it is smaller, unless given |  |
| `--ymax <FREQUENCY>` | Top of the frequency axis of the damage plot, to give plots of several samples the same scale: above 0 and at most 1. Chosen from the data unless given |  |
| `--title <TEXT>` | Title of the plots and the report; the name of the input file of the run unless given |  |
| `-h, --help` | Print help |  |

## In a terminal

`-h` shows this summary, `--help` the full text above.

![`damageprofiler-rs report -h` in a terminal](../images/help/report.svg)
