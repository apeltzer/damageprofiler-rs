# 0031: The fits against simulations and other tools

| | |
| --- | --- |
| Status | Accepted on 2026-12-28 |
| Issue | M5-06 |
| Question | [PLAN.md](../../PLAN.md), milestone M5: "Validation: parameter recovery on gargammel simulations; agreement with mapDamage, ngsBriggs, PyDamage, metaDMG" |
| Code | [`tests/validation/fits`](../../tests/validation/fits): `run.sh` simulates and runs all tools, `bias.sh` repeats one simulation 120 times |
| Evidence | `results.tsv` there; the test `the_parameters_of_gargammel_are_found_and_other_tools_agree` in [`tests/fit.rs`](../../crates/damageprofiler-rs/tests/fit.rs), which fits the stored counts and runs in CI |

## How

gargammel 1.3.1 cuts fragments of 35 to 150 bases from a random genome of a million bases (30% `A`, 20% `C`, 20% `G`, 30% `T`) and puts damage on them after the model of Briggs et al., with given parameters. In between, 1% of the bases are changed, as differences between the sample and the reference. The fragments keep the place they were cut from, so no mapper has a part in the result. Each scenario has its own seeds.

gargammel up to 1.1.4 drew overhangs and nicks in another way, which doubled the damage at the first base, as its help says. Parameters given to an old version are not what a fit should find.

The other tools: mapDamage 2.2.3 with `--jukes-cantor`, metaDMG 0.5.4 and PyDamage 1.0 from pinned containers, and ngsBriggs from its source at commit `a1239ff`, as it has no release image. metaDMG and ngsBriggs state no licence. They were run, and their code was neither read nor copied.

## Results

The damage model, with the 95% confidence interval of `fit`. Those of mapDamage and ngsBriggs are in `results.tsv`.

| Scenario | Reads | Parameter | Truth | `fit` | `fit --mcmc` | mapDamage | ngsBriggs |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `strong` | 100,000 | `delta_s` | 0.7 | 0.7039 (0.6858 to 0.7226) | 0.7041 | 0.7045 | 0.7022 |
| `strong` | 100,000 | `lambda` | 0.4 | 0.3944 (0.3864 to 0.4024) | 0.3944 | 0.3946 | 0.3980 |
| `strong` | 100,000 | `delta_d` | 0.01 | 0.0099 (0.0092 to 0.0107) | 0.0100 | 0.0100 | 0.0096 |
| `strong` | 100,000 | `theta` | 0.0134 | 0.0129 (0.0127 to 0.0131) | 0.0129 | 0.0129 | not fitted |
| `weak` | 100,000 | `delta_s` | 0.1 | 0.1046 (0.0977 to 0.1122) | 0.1049 | 0.1046 | 0.1019 |
| `weak` | 100,000 | `lambda` | 0.3 | 0.3058 (0.2791 to 0.3330) | 0.3068 | 0.3056 | 0.3123 |
| `weak` | 100,000 | `delta_d` | 0.005 | 0.0056 (0.0047 to 0.0063) | 0.0056 | 0.0055 | 0.0052 |
| `weak` | 100,000 | `theta` | 0.0134 | 0.0131 (0.0129 to 0.0132) | 0.0131 | 0.0131 | not fitted |
| `long` | 100,000 | `delta_s` | 0.4 | 0.4070 (0.3997 to 0.4145) | 0.4072 | 0.4070 | 0.4030 |
| `long` | 100,000 | `lambda` | 0.15 | 0.1529 (0.1406 to 0.1652) | 0.1535 | 0.1531 | 0.1531 |
| `long` | 100,000 | `delta_d` | 0.02 | 0.0208 (0.0143 to 0.0264) | 0.0209 | 0.0208 | 0.0199 |
| `long` | 100,000 | `theta` | 0.0134 | 0.0132 (0.0130 to 0.0133) | 0.0132 | 0.0132 | not fitted |
| `strong-10k` | 10,000 | `delta_s` | 0.7 | 0.6883 (0.6320 to 0.7503) | 0.6904 | 0.6895 | 0.6723 |
| `strong-10k` | 10,000 | `lambda` | 0.4 | 0.3973 (0.3702 to 0.4249) | 0.3981 | 0.3979 | 0.3896 |
| `strong-10k` | 10,000 | `delta_d` | 0.01 | 0.0119 (0.0094 to 0.0143) | 0.0119 | 0.0119 | 0.0101 |
| `strong-10k` | 10,000 | `theta` | 0.0134 | 0.0131 (0.0126 to 0.0137) | 0.0131 | 0.0131 | not fitted |
| `strong-1k` | 1,000 | `delta_s` | 0.7 | 0.7356 (0.5626 to 0.9677) | 0.7584 | 0.7511 | 0.7352 |
| `strong-1k` | 1,000 | `lambda` | 0.4 | 0.4183 (0.3385 to 0.5028) | 0.4281 | 0.4245 | 0.4281 |
| `strong-1k` | 1,000 | `delta_d` | 0.01 | 0.0071 (0.0006 to 0.0138) | 0.0079 | 0.0077 | 0.0081 |
| `strong-1k` | 1,000 | `theta` | 0.0134 | 0.0150 (0.0132 to 0.0170) | 0.0151 | 0.0150 | not fitted |

- **With 100,000 reads every parameter is within 0.01 of the truth**, the tolerance of the plan (OP-11): the largest difference is 0.007. With 1,000 it is up to 0.04, and the intervals say so.
- **All 15 intervals of the three parameters of damage hold the truth.** Those of `theta` miss it in all three scenarios with 100,000 reads and damage, for the reason below.
- **`fit --mcmc` and mapDamage agree** to 0.0012 with 100,000 reads, and to less than a tenth of a posterior standard deviation with 1,000.
- **ngsBriggs** finds the same within the intervals of both. It has no `theta`, and fits one nick frequency (0.03 here) where mapDamage's model has one for each position.
- **Without damage** (`none`, not in the table) `delta_d` is 0 to 0.0002, and the intervals of `delta_s` and `lambda` are 0 to 1: the data say nothing of overhangs.

The decay:

| Scenario | Number | `fit` | metaDMG | PyDamage |
| --- | --- | --- | --- | --- |
| `strong` | `amplitude` | 0.2083 | 0.2084 | 0.207 |
| `strong` | `decay` | 0.3951 | 0.3947 | 0.395 |
| `strong` | `background` | 0.0102 | 0.0101 | 0.012 |
| `weak` | `amplitude` | 0.0339 | 0.0339 | 0.034 |
| `weak` | `decay` | 0.3047 | 0.3032 | 0.336 |
| `weak` | `background` | 0.0068 | 0.0067 | 0.009 |
| `long` | `amplitude` | 0.1655 | 0.1657 | 0.163 |
| `long` | `decay` | 0.1513 | 0.1510 | 0.151 |
| `long` | `background` | 0.0167 | 0.0165 | 0.021 |
| `strong-10k` | `amplitude` | 0.2024 | 0.2025 | 0.203 |
| `strong-10k` | `decay` | 0.3959 | 0.3956 | 0.406 |
| `strong-10k` | `background` | 0.0115 | 0.0114 | 0.014 |
| `strong-1k` | `amplitude` | 0.2072 | 0.2072 | 0.221 |
| `strong-1k` | `decay` | 0.4181 | 0.4181 | 0.459 |
| `strong-1k` | `background` | 0.0089 | 0.0089 | 0.016 |

- **metaDMG** fits the same curve to both ends, with a beta-binomial likelihood. The numbers agree within 0.002.
- **PyDamage** fits by least squares to the 5' end alone, and is close to both.
- **Without damage** `fit` has a p-value of 0.91 and PyDamage 1.0. With damage they are 5e-64 or less, and 0.

## A bias that the model of mapDamage has

Repeating `strong` with 40 seeds shows what one run cannot. The more the sample differs from the reference, the more `theta` and `lambda` are too low, and `delta_d` too high:

| Differences | Parameter | Truth | Mean of 40 | Off by, in standard errors | 95% intervals that hold the truth |
| --- | --- | --- | --- | --- | --- |
| 0% | `delta_d` | 0.01 | 0.00999 | -0.1 | 39 of 40 |
| 0% | `delta_s` | 0.7 | 0.69904 | -0.8 | 40 of 40 |
| 0% | `lambda` | 0.4 | 0.39949 | -0.9 | 39 of 40 |
| 0.2% | `theta` | 0.00267 | 0.00263 | -5.7 | 33 of 40 |
| 0.2% | `delta_d` | 0.01 | 0.01005 | 1.1 | 38 of 40 |
| 0.2% | `delta_s` | 0.7 | 0.69994 | 0.0 | 38 of 40 |
| 0.2% | `lambda` | 0.4 | 0.39890 | -2.1 | 39 of 40 |
| 1% | `theta` | 0.01342 | 0.01318 | -16.4 | 11 of 40 |
| 1% | `delta_d` | 0.01 | 0.01045 | 7.8 | 33 of 40 |
| 1% | `delta_s` | 0.7 | 0.69884 | -0.8 | 38 of 40 |
| 1% | `lambda` | 0.4 | 0.39586 | -5.7 | 32 of 40 |


The reason is how the model finds the nick frequencies: `C>T / (C>T + G>A)` at each position, from the counts as they are. Where the sample differs from the reference, some `C>T` and `G>A` are such differences, so the share is too even. At the first base `G>A` then seems to have damage that it does not have, which leaves too little for `theta`. mapDamage computes them in the same way, and its estimates are the same as ours, so it has the bias too.

- **It stays.** The model is mapDamage's by decision ([0026](0026-briggs-likelihood.md)), and the bias is far below the tolerance of 0.01 (OP-11). It matters with very many reads of a sample far from its reference, such as another species: there the intervals are narrower than the bias. *Alternative:* take the differences out of the nick frequencies, or fit one nick frequency as ngsBriggs does. The estimates would then no longer be those of mapDamage.

## Not covered

- **Single-stranded libraries.** gargammel's model with parameters is that of a double-stranded library. For a single-stranded one it only has tables of real samples, which have no true parameters.
- **Mapping, sequencing errors and contamination.** They change the counts before any fit.
- **HKY85.** Compared with mapDamage in decisions [0027](0027-maximum-likelihood.md) and [0028](0028-mcmc.md), where its transposed matrix (D-38) makes the difference.
