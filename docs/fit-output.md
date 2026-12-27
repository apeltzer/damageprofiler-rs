# Output of `damageprofiler-rs fit`

```sh
damageprofiler-rs profile -i sample.bam -r reference.fa -o results/
damageprofiler-rs fit -i results/damageprofiler-rs.json -o results/ \
    [--positions 12] [--jukes-cantor] [--nicks smoothed|raw|fixed] [--different-overhangs]
```

fits the damage model of Briggs et al. (2007), in the formulation of mapDamage 2.2.3, to the counts of a run of `profile`, and writes `fit.tsv` and `fit.json`. It fits all reads and each group of `--by`. The alignment file is not needed. `-i -` reads the summary file from standard input.

The fit finds the parameters under which the counts are most likely. Nothing is random: the same file gives the same output on every platform.

## The parameters

| Name | What it is |
| --- | --- |
| `theta` | Substitutions between the sample and the reference, per base |
| `rho` | The rate of transversions relative to that of transitions. mapDamage calls it `Rho`; it is not the usual ratio of transitions to transversions. Not fitted with `--jukes-cantor` |
| `delta_d` | The probability that a `C` in the double-stranded part of a molecule is deaminated |
| `delta_s` | The same in the single-stranded overhangs |
| `lambda` | The probability that an overhang ends at a base. The larger it is, the shorter the overhangs |
| `lambda_right` | The same for the 3' end, only with `--different-overhangs` |

## Options

- `--positions N`: the positions from each end that are fitted, 12 unless given, or the window of the run if it is smaller.
- `--jukes-cantor`: all bases equally frequent, and transversions as frequent as transitions. Otherwise HKY85, with the composition of the reference sequences if `profile` had `-r`, else that of the reference bases under the reads, and a note says so.
- `--nicks`: where the share of the damage that shows as `C>T` and not as `G>A` comes from: the data, `smoothed` along the read (for 5 to 49 positions) or `raw`, or `fixed`, with `C>T` alone at the 5' end and `G>A` alone at the 3' end. If the data have no `C>T` and `G>A` at some position, it is fixed for that set of reads, and a note says so. For a run with `--library ss`, all damage is `C>T`, and the option is refused.
- `--different-overhangs`: a `lambda` for each end.

## `fit.tsv`

One line per set of reads and parameter:

| Column | What it holds |
| --- | --- |
| `stratum` | `all`, or the name of the group |
| `reads` | Its reads |
| `parameter` | The name from the table above |
| `estimate` | The most likely value; `NA` if the data say nothing of it, such as `lambda` without damage |
| `lower`, `upper` | The 95% confidence interval; `inf` if `rho` or `theta` has no upper limit |

Numbers have six significant digits. A group without reads has no lines, and a warning counts such groups.

## `fit.json`

The same numbers, with `null` for `NA` and `inf`, the settings, and for each set of reads the log-likelihood and the nick frequencies that were used. The layout has `format_version` 0.1: it can still change before the first release.

## Reading the numbers

- **Look at the interval first.** With little damage, `delta_s` and `lambda` can have intervals from 0 to 1, and their estimates then mean nothing.
- **The intervals are for reads that follow the model.** They take the nick frequencies as known and the reads as alike. With millions of reads they are very narrow, and what the model leaves out is larger.
- **After UDG treatment** the estimates describe the damage that is left; the model knows no treatment.
- **Other numbers than mapDamage's are expected with HKY85.** mapDamage uses the transpose of the matrix of substitutions. On real data that moves `theta` and `rho` by 5 to 27%, and on a sample after full UDG treatment `delta_s` by 49% and `lambda` by 29% ([decision 0027](decisions/0027-maximum-likelihood.md#the-effect-of-mapdamages-transposed-matrix)). With `--jukes-cantor` the matrices are the same. mapDamage also counts deleted bases as unchanged ([D-38 to D-40](deviations.md#the-damage-model)).

## Exit codes

0 on success, also when there was nothing to fit. 1 for an error on the command line, also more positions than the run counted. 2 for a file that is missing or no summary file of `profile`, or a reference without all four bases. 3 for a summary file of another format version.
