# Output of `damageprofiler-rs fit`

```sh
damageprofiler-rs profile -i sample.bam -r reference.fa -o results/
damageprofiler-rs fit -i results/damageprofiler-rs.json -o results/ \
    [--positions 12] [--ends both|5p|3p] [--jukes-cantor] [--nicks smoothed|raw|fixed] \
    [--different-overhangs] [--threads 1] \
    [--mcmc] [--seed 0] [--iter 50000] [--burn 10000] [--adjust 10] [--var-disp] \
    [--emit mapdamage-2.2.3]
```

fits the damage model of Briggs et al. (2007), in the formulation of mapDamage 2.2.3, to the counts of a run of `profile`, and writes `fit.tsv` and `fit.json`. In `decay.tsv` it says whether the damage falls off from the ends at all, with a test for each group. It fits all reads and each group of `--by`. The alignment file is not needed. `-i -` reads the summary file from standard input.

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
| `dispersion` | The size parameter of the negative binomial lengths of overhangs, only drawn with `--mcmc --var-disp`; otherwise 1, which makes them geometric |

## Options

- `--positions N`: the positions from each end that are fitted, 12 unless given, or the window of the run if it is smaller.
- `--jukes-cantor`: all bases equally frequent, and transversions as frequent as transitions. Otherwise HKY85, with the composition of the reference sequences if `profile` had `-r`, else that of the reference bases under the reads, and a note says so.
- `--nicks`: where the share of the damage that shows as `C>T` and not as `G>A` comes from: the data, `smoothed` along the read (for 5 to 49 positions) or `raw`, or `fixed`, with `C>T` alone at the 5' end and `G>A` alone at the 3' end. If the data have no `C>T` and `G>A` at some position, it is fixed for that set of reads, and a note says so. For a run with `--library ss`, all damage is `C>T`, and the option is refused.
- `--different-overhangs`: a `lambda` for each end.
- `--ends 5p` or `3p`: that end alone, as `--forward` and `--reverse` of mapDamage.
- `--threads N`: groups fitted at the same time. The files are the same for any number.

## `fit.tsv`

One line per set of reads and parameter:

| Column | What it holds |
| --- | --- |
| `stratum` | `all`, or the name of the group |
| `reads` | Its reads |
| `parameter` | The name from the table above |
| `estimate` | The most likely value; `NA` if the data say nothing of it, such as `lambda` without damage ([too little data](#too-little-data)) |
| `lower`, `upper` | The 95% confidence interval; `inf` if `rho` or `theta` has no upper limit |

Numbers have six significant digits. A value less than 0.000001 from the end of what is possible is given as that end, and so is a `rho` below 0.00001 or above 100,000.

## `decay.tsv`

One line per set of reads, with a simpler curve that needs fewer reads: the frequency of damage at a position is `background + amplitude * (1 - decay)^(position - 1)`. It is fitted to both ends together, or to that of `--ends`, over the same positions as the damage model. It suits many small groups, such as the references of a metagenome (`profile --by reference`).

| Column | What it holds |
| --- | --- |
| `stratum`, `reads` | As in `fit.tsv` |
| `covered`, `damaged` | The reference bases that can show the damage of the library, `C` at the 5' end and `G` at the 3' end for a double-stranded one, and how many do |
| `amplitude`, `amplitude_lower`, `amplitude_upper` | How much more frequent damage is at the first base than far from the end, with its 95% confidence interval |
| `decay`, `decay_lower`, `decay_upper` | The share of that which is lost from one position to the next; `NA` if its interval is 0 to 1, as where the amplitude is 0 |
| `background`, `background_lower`, `background_upper` | The frequency far from the ends |
| `constant` | The frequency if it is the same at every position |
| `statistic` | Twice the difference of the log-likelihoods of the curve and the constant |
| `p_value` | How likely such a statistic is without decay (chi-squared, two degrees of freedom; on the safe side) |
| `q_value` | The p-value adjusted for the number of groups after Benjamini and Hochberg; `NA` for all reads, which are no group |

Groups below a q-value of 0.05 have at most about 5% false findings among them. With very many reads even a small bias at the ends is significant, so look at the amplitude first. And a bias of the first base that is not damage passes for it: if `decay` is near 1 and the library was not treated with UDG, check in `frequencies.tsv` that the other substitutions, such as `A>T`, are not as frequent at position 1. One modern genome of the test data is such a case. `fit.json` has the same under `decay`. See [decision 0030](decisions/0030-exponential-decay.md), also for how it compares with PyDamage.

## Too little data

`fit` has no least number of reads. Every set of reads has all its lines in `fit.tsv` and `decay.tsv` however few it has, and the intervals say what the numbers are worth. Too little data is no error: the exit code is 0, and messages count the sets concerned.

| Case | What is written |
| --- | --- |
| The data exclude no value of a parameter: its 95% interval is all that is possible (0 to 1, or 0 to `inf`) | `NA` as the estimate, beside that interval. The same holds for the amplitude, decay and background in `decay.tsv` |
| No base was counted at the fitted positions, such as in a file without reads | `NA` for every estimate and for the test, beside the full intervals. No lines in `posterior.tsv` and `correction.tsv`, and no files of mapDamage for `--emit`, since only the priors would speak |
| No reference base that can show damage, such as in a few reads without `C` and `G` | `NA` for the test and its curve; the group does not count for the q-values of the others. `theta` can still be fitted |
| `profile` had no `-r`, and the reads cover not all four bases | As without a base for the damage model, since HKY85 needs their shares; `decay.tsv` is not affected. `--jukes-cantor` fits all the same. That a reference file lacks a base is an error |
| No `C>T` and `G>A` at some position | The nick frequencies are fixed, as with `--nicks fixed` |
| A posterior distribution of a parameter that is `NA` in `fit.tsv` | It is written, but shows mostly the prior. For `delta_s` and `lambda` that is any value from 0 to 1 |

**A large p-value is no proof that there is no damage.** With few reads look at `amplitude_upper`, the most damage that the data allow. The test is on the safe side for any number of reads: without decay, about 2% of p-values or fewer were below 0.05 in simulations with 1 to 400 reads per position.

See [decision 0032](decisions/0032-too-little-data.md).

## The posterior distribution: `--mcmc`

With `--mcmc`, `fit` also draws from the posterior distribution of the parameters, with the Markov chain and the priors of mapDamage. It takes about a second for a set of reads. The same `--seed` gives the same draws on every platform, for each group whichever other groups there are. The options are mapDamage's: `--iter` draws are kept, after `--adjust` rounds of `--burn` iterations each, in which the sizes of the steps are adjusted. mapDamage's `--rand` is not needed, since the chain begins at the maximum of the likelihood.

### `posterior.tsv`

One line per set of reads and parameter:

| Column | What it holds |
| --- | --- |
| `stratum`, `reads`, `parameter` | As in `fit.tsv` |
| `mean`, `sd`, `median` | Of the draws |
| `lower`, `upper` | The central 95% of the draws |
| `effective_draws` | How many independent draws would give the mean as precisely. Below 100, a warning asks for more |
| `acceptance` | The share of draws that differ from the one before; around 0.1 to 0.3 is as it should be |

`fit.json` has the same under `posterior`, and the settings under `settings.mcmc`.

### `correction.tsv`

How likely a substitution is damage and not a difference between the sample and the reference, averaged over the draws:

| Column | What it holds |
| --- | --- |
| `stratum` | As in `fit.tsv` |
| `end`, `position` | `5p` or `3p`, and the position from that end, from 1 |
| `C>T` | The probability for a `T` where the reference has a `C` |
| `G>A` | The probability for an `A` where the reference has a `G` |

`fit.json` has it under `correction`, by end and substitution, as lists that begin at the end of the molecule. The probabilities come from the model and the position alone, not from the read or its qualities. They differ from mapDamage's, which takes each parameter from another draw (D-43) and, with HKY85, a transposed matrix (D-38); see [decision 0029](decisions/0029-correction-probabilities.md).

### The files of mapDamage

`--emit mapdamage-2.2.3` also writes six files of mapDamage, of all reads, into `compat/mapdamage/results_<input>/`, where `profile` puts its tables in mapDamage's layout if it is given the same `-o`:

| File | What it holds |
| --- | --- |
| `Stats_out_MCMC_iter.csv` | Every draw, with its log-likelihood |
| `Stats_out_MCMC_iter_summ_stat.csv` | Mean, standard deviation, acceptance ratio, and the quantiles in steps of 2.5% |
| `Stats_out_MCMC_trace.pdf`, `Stats_out_MCMC_hist.pdf` | The draws along the chain, and their histograms, drawn in the style of this tool |
| `Stats_out_MCMC_correct_prob.csv` | The probabilities of `correction.tsv`, with positions from -1 at the 3' end |
| `Stats_out_MCMC_post_pred.pdf` | The frequencies in the data as lines, and as bars the central 95% of those that reads from the model would have. A line outside of the bars is something the model does not explain |

## `fit.json`

The same numbers, with `null` for `NA` and `inf` (an estimate of `null` is `inf` if its lower end is above 0, and otherwise `NA`), the settings, and for each set of reads the log-likelihood and the nick frequencies that were used. The layout has `format_version` 1.0. [Every key](json/fit.md) is described in the JSON Schema [`schema/fit-1.0.schema.json`](../schema/fit-1.0.schema.json), and a change is numbered as in [the summary file](profile-output.md#damageprofiler-rsjson).

## Reading the numbers

- **Look at the interval first.** With little damage, those of `delta_s` and `lambda` can be nearly 0 to 1, and their estimates then mean little. If they are 0 to 1, there is no estimate.
- **The intervals are for reads that follow the model.** They take the nick frequencies as known and the reads as alike. With millions of reads they are very narrow, and what the model leaves out is larger.
- **For a sample far from its reference** and many reads, `theta` and `lambda` come out slightly too low, as they do in mapDamage: with 1% of the bases different, by 2% and 1% of their values. The intervals do not include that ([decision 0031](decisions/0031-validation-of-the-fits.md)).
- **After UDG treatment** the estimates describe the damage that is left; the model knows no treatment.
- **Other numbers than mapDamage's are expected with HKY85.** mapDamage uses the transpose of the matrix of substitutions. On real data that moves `theta` and `rho` by 5 to 27%, and on a sample after full UDG treatment `delta_s` by 49% and `lambda` by 29% ([decision 0027](decisions/0027-maximum-likelihood.md#the-effect-of-mapdamages-transposed-matrix)). With `--jukes-cantor` the matrices are the same. mapDamage also counts deleted bases as unchanged ([D-38 to D-40](deviations.md#the-damage-model)).

## Exit codes

0 on success, also when there was [too little to fit](#too-little-data). 1 for an error on the command line, also more positions than the run counted. 2 for a file that is missing or no summary file of `profile`, or a reference without all four bases. 3 for a summary file of another format version.
