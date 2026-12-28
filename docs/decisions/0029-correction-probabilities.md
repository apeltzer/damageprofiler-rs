# 0029: How likely a substitution is damage, and the posterior prediction

| | |
| --- | --- |
| Status | Accepted on 2026-12-28 |
| Issue | M5-04 |
| Question | [PLAN.md](../../PLAN.md), milestone M5: "Correction-probability table from joint posterior draws" |
| Code | [`briggs/predict.rs`](../../crates/damageprofiler-core/src/briggs/predict.rs), [`plot/predictive.rs`](../../crates/damageprofiler-core/src/plot/predictive.rs), and `fit --mcmc` in [`fit.rs`](../../crates/damageprofiler-rs/src/fit.rs) |
| Evidence | The unit tests of both files; [`tests/fit.rs`](../../crates/damageprofiler-rs/tests/fit.rs) against `correct_prob.tsv`, from 80 runs of mapDamage 2.2.3, in [`tests/fixtures/mcmc`](../../tests/fixtures/mcmc) |

## Decision

- **The formula is mapDamage's.** Of a `T` where the reference has a `C`, the probability of being damage is `same * damage / (same * damage + other)`: `same` is the probability that the sample has the `C` too, `damage` that a `C` is read as `T` at that position, and `other` that the sample itself has a `T`. An `A` where the reference has a `G` is treated likewise.
- **The parameters of a draw stay together** (D-43). mapDamage takes 10,000 samples in which each parameter comes from another draw of the chain (its open issue #64), which loses that the parameters depend on each other: where `lambda` is high, so is `delta_d`, with a correlation of 0.88 on the synthetic reads. Here the table is the mean over all draws, each taken whole. That needs no random numbers. *Alternative:* a switch for mapDamage's way, which nobody should want.
- **The matrix of substitutions is the right way round,** as everywhere (D-38, [decision 0026](0026-briggs-likelihood.md)).
- **`--mcmc` always writes the table**, for all reads and each group, as `correction.tsv` and in `fit.json`. It takes little time beside the chain. `--emit mapdamage-2.2.3` writes it as `Stats_out_MCMC_correct_prob.csv` too.
- **The posterior-predictive plot comes with `--emit` alone**, as the other plots of the chain. For each of 10,000 draws, spread evenly over the chain, it draws as many reads as there are and shows the central 95% of their frequencies. The random numbers come from the same seed as the chain, but from another stream of it.
- **No option to choose the substitutions in the plot.** It shows `C>T`, `G>A` and the mean of the ten others.

Not part of this: changing base qualities in a BAM file, for which mapDamage uses this table (`--rescale`).

## Evidence

- **By hand.** One draw gives what the formula gives, and several give the mean over them.
- **The drawn numbers.** Binomial numbers have their exact distribution for up to 1,000 trials (chi-squared), and their mean and variance for up to 50 million.
- **mapDamage's table from mapDamage's draws.** With each parameter drawn on its own and its transposed matrix, the formula gives its table to 0.0006, or 0.001 with `--var-disp`. So nothing else is different.
- **Against mapDamage 2.2.3**, the mean over 20 runs with each setting, on the 2,000 reads of `simulated`:

  | Setting | Largest difference | What joint draws change in mapDamage's own chains |
  | --- | --- | --- |
  | `--jukes-cantor` | 0.0030 | 0.0026 |
  | `--jukes-cantor --diff-hangs` | 0.0027 | 0.0022 |
  | `--jukes-cantor --var-disp` | 0.0046 | 0.0052 |
  | HKY85 | 0.022 | 0.0027, and the transposed matrix up to 0.016 with the same draws |

  With HKY85 the rest comes from `theta` and `rho`, which the transposed matrix moves too ([decision 0028](0028-mcmc.md)). The genome has 50% GC; the effect grows with the composition.

## Limits

- The table says how likely damage is for *a* substitution at a position, from the model alone. It knows nothing of the read, its qualities or the site: at a position where the sample often differs from the reference, the truth is lower.
- The plot shows the spread that the model expects. A frequency outside of its bar is something the model does not explain, such as a bias in the first bases, and with millions of reads the bars are so narrow that most data lie outside.
