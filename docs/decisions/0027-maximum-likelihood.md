# 0027: The maximum-likelihood fit of the damage model

| | |
| --- | --- |
| Status | Accepted on 2026-12-27 |
| Issue | M5-02 |
| Question | [PLAN.md](../../PLAN.md), milestone M5: "Deterministic maximum-likelihood fit with intervals" |
| Code | [`briggs/fit.rs`](../../crates/damageprofiler-core/src/briggs/fit.rs) and the command [`fit.rs`](../../crates/damageprofiler-rs/src/fit.rs) |
| Evidence | The unit tests of `briggs/fit.rs`, [`tests/fit.rs`](../../crates/damageprofiler-rs/tests/fit.rs), and the measurements below |

## Decision

- **`fit` reads the summary file of `profile`.** It has all counts, the composition of the reference and the kind of library, for all reads and each group, so nothing is counted again. *Not yet:* mapDamage's tables and alignment files, which section 7 of the plan also names. For an alignment file, `profile` comes first.
- **What is fitted:** `theta`, `rho`, `delta_d`, `delta_s` and `lambda`, with `--different-overhangs` also `lambda_right`; with `--jukes-cantor` not `rho`. The overhangs are geometric. The dispersion of negative binomial ones (`--var-disp` of mapDamage) is in the likelihood but is not fitted; the Markov chain can draw it (decision [0028](0028-mcmc.md)).
- **Defaults as in mapDamage:** 12 positions from each end, HKY85, smoothed nick frequencies, the same overhangs at both ends.
- **Deleted bases are left out** (D-40), as in the frequencies of `profile`. *Alternative:* count them as unchanged, as mapDamage does.
- **The composition** is that of the reference sequences if `profile` had `-r`. Without it, the reference bases under the reads at the fitted positions stand in, and a note says so. *Alternative:* refuse such a file, which would need `-r` for every fit.
- **Own code for the climb**, not `argmin`, and no `statrs`: Fisher scoring with Marquardt's damping. The model has six parameters at most, and the information matrix of multinomial counts follows from the probabilities alone. All arithmetic is that of decision [0008](0008-determinism.md).
- **Seven fixed starts.** Where there is little damage, the likelihood has several peaks along `lambda`, and one start finds the wrong one.
- **Intervals from the profile likelihood**, 95%: the values of a parameter for which the log-likelihood, at the best values of the others, is within 1.9207 of the maximum. *Alternative:* the estimate plus and minus 1.96 standard errors, which is quicker, but leaves the range of 0 to 1 and means nothing at a bound, where `delta_s` and `delta_d` often are. Each end is tried again from all starts.
- **`NA` where the data say nothing.** Without damage, every `lambda` is as likely as any other. A number there would be an accident of the start.

## What the intervals do not cover

- The nick frequencies are taken as known, as in mapDamage. They come from the same data.
- The bases are taken as independent draws. Reads that differ in their damage, as in a mixture of old and modern DNA, spread more than that.
- At a bound, 95% is approximate.

With millions of reads the intervals are very narrow, and what the model leaves out is then larger than they are.

## The effect of mapDamage's transposed matrix

Decision [0026](0026-briggs-likelihood.md) left open how far estimates with HKY85 differ from mapDamage's because its matrix is transposed (D-38). Measured on 2026-12-27 by fitting the same counts twice in R, with mapDamage's functions, once with each matrix; everything else is the same. These are maxima of the likelihood, not runs of mapDamage's MCMC.

| Data | Reads | GC of the reference | `theta` | `rho` | `delta_d` | `delta_s` | `lambda` |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `simulated` (fixture) | 2,000 | 0.50 | +1.1% | -1.1% | -0.2% | 0 | 0.0% |
| `hg00096-chr20` | 2,885,340 | 0.44 | -8.3% | +9.1% | 0 to 0.00036 | 0 | -0.2% |
| `jk2067` | 125,285 | 0.56 | +4.9% | -4.6% | 0 | **+49%** (0.050 to 0.074) | **+29%** (0.57 to 0.74) |
| `jk2134-ena` | 204,658 | 0.45 | -9.3% | +10.2% | +8.5% | +0.9% | +0.7% |
| `jk2782-mammoth-mt` | 1,197 | 0.39 | -18.5% | +22.6% | +12.3% | +0.2% | -0.3% |
| `jk2802-mammoth-mt` | 1,544 | 0.39 | -21.0% | +26.5% | +7.3% | 0.0% | -0.1% |

The change is from the right matrix to the transpose. "GC" is the share of C and G in the composition that the fit used.

- `theta` and `rho` move by 5 to 27% on real data. They move most where the composition is furthest from balance.
- The damage parameters move little where there is much damage, `delta_d` by up to 12%. Where little is left, as in `jk2067` after full UDG treatment, `delta_s` moves by a half and `lambda` by nearly a third.
- With 100,000 reads and more, the change is larger than the interval: about three times its half-width for `delta_s` and `lambda` of `jk2067`, and for `delta_d` of `jk2134-ena`. With a few thousand it is within it.
- In the files with hardly any damage (`modern-*`, `sarscov2-minimap2`) `delta_s` and `lambda` can be almost anything with either matrix.

So a difference from mapDamage of this size with HKY85 is expected, and is no sign of an error. With `--jukes-cantor` the matrices are the same. A comparison with runs of mapDamage itself comes with M5-06.

## Evidence

- **Against R.** `nlminb` of R 4.6.2 on the likelihood written with mapDamage's own functions, with the matrix the right way round.
  - `simulated`: the estimates and log-likelihoods with HKY85 and Jukes-Cantor agree to a relative 1e-5. R finds the ends of the five intervals by itself, with `uniroot`, and they agree to the same. `tests/fit.rs` has the numbers.
  - 12 real datasets, 197 to 2.9 million reads: at all 120 ends of our intervals, the log-likelihood that R finds has dropped by 1.9207, to 0.002, or the end is a bound where it has dropped by less.
- **Known parameters.** Expected counts give the parameters back to 1e-5. In 200 random draws, each 95% interval has the true value in 179 to 200. A draw of 100,000 reads gives every parameter within 0.01, and `rho` within 0.03.
- **Platforms.** 20 runs of `fit` are part of `cargo xtask determinism`; an arm64 build and an x86_64 build under Rosetta 2 write the same files.
- **Planted mistakes.** 20, of which the tests catch 15. The other five are another start for `theta`, one start in place of seven for the maximum, no shorter step after one that reached a bound, a worse step there, and no guard against a higher peak. They change no result of the tests. Three of them, tried on the 12 real datasets, changed the last digit of a few estimates, and `theta` where it is practically 0. These parts are kept as safeguards.
- **Time.** At most 0.03 s for a sample; 1.3 s for `jk2067` with 77 sets of reads (one Mac, release build).
