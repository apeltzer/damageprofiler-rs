# From mapDamage2

mapDamage does everything in one run. Here there are three commands, and each reads what the one before it wrote:

| Step | mapDamage 2.2.3 | Here |
| --- | --- | --- |
| Count and plot | always | `profile` |
| Estimate the damage model | unless `--no-stats` is given | `fit` |
| Lower the qualities of damaged bases | with `--rescale` | `rescale` |

R is not needed.

## Common calls

**Tables and plots only**, `mapDamage -i sample.bam -r reference.fa -d results --no-stats -y 0.3 -m 25`:

```sh
damageprofiler-rs profile -i sample.bam -r reference.fa -o results --ymax 0.3 --plot-positions 25 --emit mapdamage-2.2.3
```

**With the damage model**, `mapDamage -i sample.bam -r reference.fa -d results`:

```sh
damageprofiler-rs profile -i sample.bam -r reference.fa -o results --emit mapdamage-2.2.3
damageprofiler-rs fit -i results/damageprofiler-rs.json -o results --mcmc --emit mapdamage-2.2.3
```

**With rescaling**, `mapDamage -i sample.bam -r reference.fa -d results --rescale`:

```sh
damageprofiler-rs profile -i sample.bam -r reference.fa -o results
damageprofiler-rs fit -i results/damageprofiler-rs.json -o results --mcmc
damageprofiler-rs rescale -i sample.bam -r reference.fa -o rescaled.bam --correction results/correction.tsv
```

For a single-stranded library, add `--library ss` to `profile`. `fit` and `rescale` learn it from the files.

## What changes

- **The tables of `--emit mapdamage-2.2.3` are mapDamage's**, but for their first line and [a few rare reads](../deviations.md#mapdamage-223). MultiQC reads them.
- **The tables of `profile` itself count from the ends of the molecule**, clipped bases included. mapDamage counts from the ends of the alignment.
- **The estimates of `fit` differ**, by more than chance. mapDamage's likelihood has a transposed matrix, which `fit` does not repeat. On real data `theta` and `rho` moved by 5 to 27%, and `delta_s` and `lambda` by up to 49% where little damage was left. Do not compare values from both tools in one study. [Deviations](../deviations.md#the-damage-model) has the details.
- **Runs can be repeated.** `fit --mcmc` starts from `--seed`, and mapDamage's chain has no seed.
- **`rescale` treats clipped reads and pairs otherwise.** `--compat mapdamage-2.2.3` does what mapDamage does. It also takes the `Stats_out_MCMC_correct_prob.csv` of an old run of mapDamage as `--correction`.

## Input and counting

| mapDamage 2.2.3 | Here | |
| --- | --- | --- |
| `-i`, `--input` | `profile -i` | Also CRAM |
| `-r`, `--reference` | `profile -r` | Not needed if the reads have `MD` tags, but then there is no `dnacomp.txt` |
| `-d`, `--folder` | `profile -o` | Has to be given. mapDamage's files go into `compat/mapdamage/results_<input>/` below it |
| `-n`, `--downsample` | `profile --subsample` | For a fraction. For a number of random reads there is nothing the same: `--max-reads` takes the first reads of the file |
| `--downsample-seed` | `profile --seed` | The same seed chooses other reads than in mapDamage |
| `--merge-reference-sequences` | none | `profile` counts all references together unless `--by reference` is given. The tables of `--emit` always have rows for each |
| `-l`, `--length` | `profile --window` | 25 unless given, not 70. The tables of `--emit` always have 70 positions |
| `-a`, `--around` | `profile --around` | The tables of `--emit` always have 10 |
| `-Q`, `--min-basequal` | `profile --min-baseq` | Reads without qualities are left out |
| `-f`, `--fasta` | none | |
| `-q`, `--quiet` | none | Messages go to standard error |
| `-v`, `--verbose` | none | |
| `--version` | `damageprofiler-rs --version` | |
| `-h`, `--help` | `damageprofiler-rs --help` | |

## Plots

| mapDamage 2.2.3 | Here | |
| --- | --- | --- |
| `--plot-only` | `report` | Reads `damageprofiler-rs.json`, not a folder of mapDamage |
| `--no-plot` | `profile --no-plots --no-report` | |
| `-y`, `--ymax` | `profile --ymax` | Chosen from the data unless given, not 0.3 |
| `-m`, `--readplot` | `profile --plot-positions` | 25 in both |
| `-b`, `--refplot` | none | The base composition is in `composition.tsv` and is not plotted |
| `-t`, `--title` | `profile --title` | |
| `--theme-bw` | none | |

`report` takes the plot options too, so that a plot can be drawn again without counting again.

## Damage model

| mapDamage 2.2.3 | Here | |
| --- | --- | --- |
| `--no-stats` | none | Do not run `fit` |
| `--stats-only` | `fit` | Reads `damageprofiler-rs.json`, not a folder of mapDamage |
| `--single-stranded` | `profile --library ss` | |
| `--seq-length` | `fit --positions` | 12 in both |
| `--burn` | `fit --mcmc --burn` | 10,000 in both |
| `--adjust` | `fit --mcmc --adjust` | 10 in both |
| `--iter` | `fit --mcmc --iter` | 50,000 in both |
| `--rand` | none | The chain starts at the maximum of the likelihood |
| `--forward` | `fit --ends 5p` | |
| `--reverse` | `fit --ends 3p` | |
| `--var-disp` | `fit --mcmc --var-disp` | |
| `--jukes-cantor` | `fit --jukes-cantor` | |
| `--diff-hangs` | `fit --different-overhangs` | |
| `--fix-nicks` | `fit --nicks fixed` | |
| `--use-raw-nick-freq` | `fit --nicks raw` | |
| `--check-R-packages` | none | There is no R |

Without `--mcmc`, `fit` gives the maximum of the likelihood with intervals. That takes much less time, but does not write the file that `rescale` needs.

## Rescaling

| mapDamage 2.2.3 | Here | |
| --- | --- | --- |
| `--rescale`, `--rescale-only` | `rescale --correction` | After `fit --mcmc` |
| `--rescale-out` | `rescale -o` | |
| `--rescale-length-5p` | `rescale --length-5p` | |
| `--rescale-length-3p` | `rescale --length-3p` | |

## Files

`profile` and `fit` write the files in the first column with `--emit mapdamage-2.2.3`, but for those marked "not written". The second column is where the same numbers are without it.

| mapDamage 2.2.3 | Here |
| --- | --- |
| `misincorporation.txt` | [`counts.tsv`](../profile-output.md#countstsv) |
| `5pCtoT_freq.txt`, `3pGtoA_freq.txt` | [`frequencies.tsv`](../profile-output.md#frequenciestsv) |
| `dnacomp.txt` | [`composition.tsv`](../profile-output.md#compositiontsv) |
| `lgdistribution.txt` | [`lengths.tsv`](../profile-output.md#lengthstsv) |
| `dnacomp_genome.csv`, not written | `reference_composition` in [`damageprofiler-rs.json`](../json/summary.md) |
| `Fragmisincorporation_plot.pdf`, `Length_plot.pdf`, not written | [`plots/`](../profile-output.md#plots) and [`report.html`](../profile-output.md#report) |
| `Stats_out_MCMC_iter.csv` | nowhere else |
| `Stats_out_MCMC_iter_summ_stat.csv` | [`posterior.tsv`](../fit-output.md#posteriortsv) |
| `Stats_out_MCMC_correct_prob.csv` | [`correction.tsv`](../fit-output.md#correctiontsv) |
| `Stats_out_MCMC_trace.pdf`, `Stats_out_MCMC_hist.pdf`, `Stats_out_MCMC_post_pred.pdf` | nowhere else |
| `Runtime_log.txt`, not written | The settings are in [`damageprofiler-rs.json`](../json/summary.md) |
