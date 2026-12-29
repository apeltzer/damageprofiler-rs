<!-- Written by `cargo xtask docs` from a schema. Change the schema, not this page. -->

# `fit.json`

What [`fit`](../commands/fit.md) writes, with the numbers of all its tables. [Output of fit](../fit-output.md) explains the terms.

This page is made from the JSON Schema of format 1.0, [`schema/fit-1.0.schema.json`](../../schema/fit-1.0.schema.json). A name in `{}` stands for each of its parts, `[]` for each entry of an array.

## The whole file

| Key | Value | Meaning |
| --- | --- | --- |
| `tool_name` | `"damageprofiler-rs"` | Always the same, to recognise the file. |
| `tool_version` | string | The version of the program that wrote the file. |
| `format_version` | `"1.0"` | The version of this layout. |
| `input` | string | The summary file of `profile` as it was named on the command line; `-` for standard input. |
| `settings` | object | How the run was set: the options, with their defaults where they were not given. |
| `strata` | array of objects | All reads first, then each group of the summary file, in its order. |

## In `settings`

| Key | Value | Meaning |
| --- | --- | --- |
| `command` | `"fit"` | The command that wrote the file. |
| `positions` | integer | Positions from each end that were fitted. |
| `substitutions` | `"hky85"`, `"jukes-cantor"` | The model of the substitutions that are not damage. |
| `composition` | object | The bases whose shares are taken as those of the genome. |
| `composition.from` | `"reference"`, `"reads"`, `"equal"` | The reference sequences; the reference bases under the reads if `profile` had no reference; or equal with Jukes and Cantor, which takes all bases as equally frequent. |
| `composition.{A,C,G,T}` | integer | How many of them are this one. |
| `nicks` | `"smoothed"`, `"raw"`, `"fixed"` | Where the share of the damage that shows as C>T was to come from, as `--nicks` says. |
| `different_overhangs` | boolean | Whether the overhangs of the 3' end were fitted on their own. |
| `ends` | `"both"`, `"5p"`, `"3p"` | The ends that were fitted. |
| `confidence` | `0.95` | What the intervals cover. |
| `mcmc` | object | The settings of `--mcmc`; not there without it. |
| `mcmc.seed` | integer | Seed of the random numbers. |
| `mcmc.iterations` | integer | Iterations that were kept. |
| `mcmc.burn_in` | integer | Iterations of each round of burn-in. |
| `mcmc.adjust` | integer | Rounds of burn-in after which the steps were adjusted. |
| `mcmc.varying_dispersion` | boolean | Whether the dispersion of the lengths of overhangs was drawn too. |

## In `strata[]`

| Key | Value | Meaning |
| --- | --- | --- |
| `name` | string | all, or the name of the group as in the summary file. |
| `reads` | integer | Its reads. |
| `nicks` | `"smoothed"`, `"raw"`, `"fixed"` | Where that share came from: fixed if the data had too little for settings.nicks. |
| `log_likelihood` | number or null | Of the fitted damage model; null if there was nothing to fit. |
| `parameters` | object | The damage model, as in fit.tsv. Which parameters are there depends on the options. |
| `parameters.theta` | object | Substitutions between the sample and the reference, per base. |
| `parameters.rho` | object | The rate of transversions relative to that of transitions; not there with Jukes and Cantor. |
| `parameters.delta_d` | object | The probability that a C in the double-stranded part is deaminated. |
| `parameters.delta_s` | object | The same in the single-stranded overhangs. |
| `parameters.lambda` | object | The probability that an overhang ends at a base. |
| `parameters.lambda_right` | object | The same at the 3' end; only with different\_overhangs. |
| `parameters.{theta,rho,delta_d,delta_s,lambda,lambda_right}.estimate` | number or null | The most likely value; null if the data say nothing of it, or if it is infinite, with lower above 0. |
| `parameters.{theta,rho,delta_d,delta_s,lambda,lambda_right}.lower` | number or null | The lower end of the 95% confidence interval; null if it is infinite. |
| `parameters.{theta,rho,delta_d,delta_s,lambda,lambda_right}.upper` | number or null | The upper end; null if it is infinite. |
| `decay` | object | The exponential decay and its test, as in decay.tsv. |
| `decay.covered` | integer | Reference bases that can show the damage of the library. |
| `decay.damaged` | integer | Those of them that do. |
| `decay.amplitude` | object | How much more frequent damage is at the first base than far from the end. |
| `decay.decay` | object | The share of that which is lost from one position to the next. |
| `decay.background` | object | The frequency far from the ends. |
| `decay.{amplitude,decay,background}.estimate` | number or null | The most likely value; null if the data say nothing of it, or if it is infinite, with lower above 0. |
| `decay.{amplitude,decay,background}.lower` | number or null | The lower end of the 95% confidence interval; null if it is infinite. |
| `decay.{amplitude,decay,background}.upper` | number or null | The upper end; null if it is infinite. |
| `decay.constant` | number or null | The frequency if it is the same at every position; null without a base that can show damage. |
| `decay.statistic` | number or null | Twice the difference of the log-likelihoods of the curve and the constant; null without such a base. |
| `decay.p_value` | number or null | How likely such a statistic is without decay; null without such a base. |
| `decay.q_value` | number or null | The p-value adjusted for the number of groups; null for all reads. |
| `posterior` | object or null | The posterior distribution of each parameter, as in posterior.tsv; null if there was nothing to fit, and not there without `--mcmc`. |
| `posterior.<name>.mean` | number | The mean of the draws. |
| `posterior.<name>.sd` | number | Their standard deviation. |
| `posterior.<name>.median` | number | Their median. |
| `posterior.<name>.lower` | number | The lower end of their central 95%. |
| `posterior.<name>.upper` | number | The upper end. |
| `posterior.<name>.effective_draws` | number | How many independent draws would give the mean as precisely. |
| `posterior.<name>.acceptance` | number | The share of draws that differ from the one before. |
| `correction` | object or null | How likely a substitution is damage, as in correction.tsv; null if there was nothing to fit, and not there without `--mcmc`. |
| `correction.{5p,3p}` | object | From this end, if it was fitted. |
| `correction.{5p,3p}.C>T` | array of numbers | For a T over a reference C at each position, the first from the end first. |
| `correction.{5p,3p}.G>A` | array of numbers | For an A over a reference G at each position, the first from the end first. |
