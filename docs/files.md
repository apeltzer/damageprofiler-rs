# All files

Every file that the commands write. The paths are below the folder of `-o`, and `<input>` is the name of the input without its ending. A test runs the commands and fails if a file is missing here, or here and not written.

## `profile`

| File | Holds | When |
| --- | --- | --- |
| [`damageprofiler-rs.json`](json/summary.md) | The settings, what happened to the reads, and the numbers of all tables | |
| [`strata.tsv`](profile-output.md#stratatsv) | The groups with their reads | |
| [`counts.tsv`](profile-output.md#countstsv) | Reference base, read base and context at each position | |
| [`frequencies.tsv`](profile-output.md#frequenciestsv) | The frequency of each substitution at each position | |
| [`lengths.tsv`](profile-output.md#lengthstsv) | Molecules per length | |
| [`edit_distance.tsv`](profile-output.md#edit_distancetsv) | Reads per edit distance | |
| [`identity.tsv`](profile-output.md#identitytsv) | Reads per identity with the reference | |
| [`composition.tsv`](profile-output.md#compositiontsv) | Bases at each position, and with `-r` those next to the molecules | |
| [`plots/damage.svg`](profile-output.md#plots) | The damage at both ends | Not with `--no-plots` |
| [`plots/lengths.svg`](profile-output.md#plots) | The lengths | Not with `--no-plots` |
| [`plots/edit_distance.svg`](profile-output.md#plots) | The edit distances | Not with `--no-plots` |
| [`plots/identity.svg`](profile-output.md#plots) | The identities | Not with `--no-plots` |
| [`report.html`](profile-output.md#report) | All of it on one page | Not with `--no-report` |

With `--emit mapdamage-2.2.3`, the [tables of mapDamage](profile-output.md#the-tables-of-mapdamage-223):

| File | Holds | When |
| --- | --- | --- |
| `compat/mapdamage/results_<input>/misincorporation.txt` | Reference and read bases at each position | |
| `compat/mapdamage/results_<input>/dnacomp.txt` | Bases at each position and next to the reads | With `-r` |
| `compat/mapdamage/results_<input>/lgdistribution.txt` | Reads per length | |
| `compat/mapdamage/results_<input>/5pCtoT_freq.txt` | `C>T` at the 5' end | |
| `compat/mapdamage/results_<input>/3pGtoA_freq.txt` | `G>A` at the 3' end | |

With `--emit pmdtools-0.60`, the [files of PMDtools](profile-output.md#the-files-of-pmdtools-060):

| File | Holds |
| --- | --- |
| `compat/pmdtools/deamination.txt` | The output of `--deamination` |
| `compat/pmdtools/platypus.txt` | The output of `--platypus` |
| `compat/pmdtools/first.txt` | The output of `--first` |

`--score-output` and `--score-table` write the two files of `score` as well, under the names that they are given.

## `report`

The plots and `report.html` of `profile`, again.

## `fit`

| File | Holds | When |
| --- | --- | --- |
| [`fit.json`](json/fit.md) | The settings and the numbers of all tables | |
| [`fit.tsv`](fit-output.md#fittsv) | The parameters of the damage model | |
| [`decay.tsv`](fit-output.md#decaytsv) | The exponential decay and its test, for each group | |
| [`posterior.tsv`](fit-output.md#posteriortsv) | The posterior distribution of the parameters | With `--mcmc` |
| [`correction.tsv`](fit-output.md#correctiontsv) | How likely a substitution is damage, for `rescale` | With `--mcmc` |

With `--mcmc --emit mapdamage-2.2.3`, [files of mapDamage](fit-output.md#the-files-of-mapdamage):

| File | Holds |
| --- | --- |
| `compat/mapdamage/results_<input>/Stats_out_MCMC_iter.csv` | Every draw |
| `compat/mapdamage/results_<input>/Stats_out_MCMC_iter_summ_stat.csv` | Their summary |
| `compat/mapdamage/results_<input>/Stats_out_MCMC_correct_prob.csv` | How likely a substitution is damage |
| `compat/mapdamage/results_<input>/Stats_out_MCMC_trace.pdf` | The draws along the chain |
| `compat/mapdamage/results_<input>/Stats_out_MCMC_hist.pdf` | Their histograms |
| `compat/mapdamage/results_<input>/Stats_out_MCMC_post_pred.pdf` | The data, and what the model would give |

## `score`, `rescale` and `trim`

These write the reads to the file of `-o`, as SAM, BAM or CRAM: [score](score-output.md#the-reads), [rescale](rescale-output.md#the-reads), [trim](trim-output.md#what-happens-to-the-bases). `score --table` writes [a table with every read](score-output.md#the-table).

## `legacy`

The files of DamageProfiler 1.1, the text files and `dmgprof.json` byte for byte. With names in `-s` or `-sf`, there is a folder with these files for each name.

| File | Holds |
| --- | --- |
| `dmgprof.json` | The numbers for MultiQC |
| `misincorporation.txt` | Reference and read bases at each position, in the layout of mapDamage |
| `5pCtoT_freq.txt` | `C>T` at the 5' end |
| `3pGtoA_freq.txt` | `G>A` at the 3' end |
| `5p_freq_misincorporations.txt` | All substitutions from the 5' end |
| `3p_freq_misincorporations.txt` | All substitutions from the 3' end |
| `lgdistribution.txt` | Reads per length and strand |
| `editDistance.txt` | Reads per edit distance |
| `DNA_comp_genome.txt` | Bases of the reference |
| `DNA_composition_sample.txt` | Bases of the reads |
| `DamagePlot.pdf`, `DamagePlot_five_prime.svg`, `DamagePlot_three_prime.svg` | The damage plot |
| `Length_plot.pdf`, `Length_plot_combined_data.svg`, `Length_plot_forward_reverse_separated.svg` | The lengths |
| `edit_distance.pdf`, `edit_distance.svg` | The edit distances |
| `<input>_summary.pdf` | All names on one page and the plots of each; beside the folders, with more than one name. Here `<input>` has its ending |
