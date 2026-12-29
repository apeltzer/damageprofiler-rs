<!-- Written by `cargo xtask docs` from the program's help. Change the help, not this page. -->

# `fit`

Estimate the parameters of the damage model from the summary file of profile.

[What it writes](../fit-output.md) · Tutorial: [many references](../tutorials/many-references.md)

```text
damageprofiler-rs fit [OPTIONS] --input <FILE> --outdir <DIR>
```

## Options

| Option | Meaning | Default |
| --- | --- | --- |
| `-i, --input <FILE>` | The summary file of a run of profile, damageprofiler-rs.json, or - for standard input |  |
| `-o, --outdir <DIR>` | Directory for fit.tsv, decay.tsv and fit.json; it is created if it does not exist |  |
| `--positions <N>` | Positions from each end to fit, at most the window of the run. 12, or the window if it is smaller, unless given |  |
| `--jukes-cantor` | Substitutions after Jukes and Cantor in place of HKY85: all bases equally frequent, and transversions as frequent as transitions |  |
| `--nicks <NICKS>` | Where the share of the damage that shows as C>T comes from, for a double-stranded library<br>`smoothed`: The data, smoothed along the read<br>`raw`: The data as they are<br>`fixed`: All at the 5' end, none at the 3' end | `smoothed` |
| `--different-overhangs` | Fit the overhangs of the 3' end on their own |  |
| `--ends <ENDS>` | Which ends to fit<br>`both`: The 5' and the 3' end<br>`5p`: The 5' end alone<br>`3p`: The 3' end alone | `both` |
| `-@, --threads <N>` | Threads for the groups. The files are the same for any number | `1` |
| `-h, --help` | Print help (see a summary with '-h') |  |

## Posterior distribution

| Option | Meaning | Default |
| --- | --- | --- |
| `--mcmc` | Also draw from the posterior distribution of the parameters, with the Markov chain and the priors of mapDamage, and write posterior.tsv and correction.tsv |  |
| `--seed <SEED>` | Seed of the random numbers. The same seed gives the same draws | `0` |
| `--iter <N>` | Iterations that are kept | `50000` |
| `--burn <N>` | Iterations of each round of burn-in | `10000` |
| `--adjust <N>` | Rounds of burn-in, after each of which the sizes of the steps are adjusted; 0 is one round without | `10` |
| `--var-disp` | Draw the dispersion of the lengths of overhangs too, which are negative binomial then and not geometric |  |
| `--emit <FORMAT>` | Also write the files of another tool<br>`mapdamage-2.2.3`: Stats\_out\_MCMC\_iter.csv, Stats\_out\_MCMC\_iter\_summ\_stat.csv, Stats\_out\_MCMC\_correct\_prob.csv, and the plots Stats\_out\_MCMC\_trace.pdf, Stats\_out\_MCMC\_hist.pdf and Stats\_out\_MCMC\_post\_pred.pdf of mapDamage 2.2.3, of all reads, in compat/mapdamage/results\_&lt;input name>/ |  |

## In a terminal

`-h` shows this summary, `--help` the full text above.

![`damageprofiler-rs fit -h` in a terminal](../images/help/fit.svg)
