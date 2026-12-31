# From DamageProfiler

There are two ways to change over:

- **`legacy`** takes the command line of DamageProfiler 1.1 and writes its files. Take it for a pipeline that should go on as before.
- **`profile`** is the command of this tool, with more input checks, more output and other rules for what is counted. Take it for new work.

## Keep the command line: `legacy`

```sh
damageprofiler-rs legacy -i sample.bam -r reference.fa -o results -l 100 -t 25 -yaxis_dp_max 0.3
```

The text files and `dmgprof.json` are those of DamageProfiler 1.1 byte for byte, its known defects included, and MultiQC reads them as before. The plots have the same names and show the same numbers in another style.

The output of `legacy` for three samples in MultiQC:

![MultiQC with a row for each of three samples in the general statistics, and the damage at both ends as lines](../images/screenshots/multiqc.png)

If the program is started under the name `damageprofiler`, for example through a link, it runs as `legacy`, and a script need not change.

What to look out for:

- **Options for Java, such as `-Xmx4g`, are ignored.** `legacy` takes out every argument that begins with `-Xm`, `-XX` or `-D`, as the start script of the Bioconda package does, so a script can keep them.
- **There is no graphical interface.** Without arguments, DamageProfiler opens one, and `legacy` ends with an error.
- **Errors have their own exit codes.** A missing input file gives exit code 2, not 0.
- **No log file is written.**
- `--compat fixed` writes the same files without [three defects](../deviations.md#defects-of-the-writers): the zeros in `editDistance.txt`, a missing tab in `misincorporation.txt`, and the mean, median and standard deviation of the lengths in `dmgprof.json`.
- `--threads` makes it faster and changes no file.

## Change to `profile`

```sh
damageprofiler-rs profile -i sample.bam -r reference.fa -o results --window 100 --ymax 0.3
```

**The numbers can change.** `profile` leaves out secondary, supplementary, duplicate and QC-fail reads, counts inserted and deleted bases, does not count soft-clipped bases, and takes the two reads of a pair as the ends of one fragment. For single or merged reads without any of these, the damage frequencies are the same. [Deviations](../deviations.md#what-is-counted) has each difference.

`--exclude-flags unmapped --pairs reads` counts the reads that DamageProfiler counts.

## Options of version 1.1

`legacy` takes every option in the first column as it is.

| DamageProfiler 1.1 | Here | |
| --- | --- | --- |
| `-i` | `profile -i` | Also CRAM, and `-` for standard input |
| `-o` | `profile -o` | |
| `-r` | `profile -r` | A `.fai` file is used if there is one and not needed |
| `-t` | `profile --window` | Positions in the tables. `--plot-positions` sets those in the plot |
| `-l` | `profile --window` | DamageProfiler 1.1 fails for any value but 100 |
| `-s` | `profile --references` | Counts the named references together. With `--by reference` each gets rows of its own in the same tables, not a folder |
| `-sf` | `profile --references-file` | As for `-s` |
| `-only_merged` | `profile --only-merged` | Reads named `MT_…` count as merged too |
| `-sslib` | `profile --library ss` | Changes which substitution is shown as damage at the 3' end. In DamageProfiler it changes the plot only |
| `-title` | `profile --title` | |
| `-yaxis_dp_max` | `profile --ymax` | Chosen from the data unless given, not 0.4 |
| `-color_c_t`, `-color_g_a`, `-color_insertions`, `-color_deletions`, `-color_other` | none | The plots are SVG files and can be edited |
| `-h`, `--help` | `profile --help` | |
| `-v`, `--version` | `damageprofiler-rs --version` | |

## Options of version 0.4.9

nf-core/eager 2 runs this version. `legacy` does not take these options, only those of 1.1.

| DamageProfiler 0.4.9 | Here | |
| --- | --- | --- |
| `--input`, `--output`, `--reference`, `--length`, `--threshold`, `--title` | `legacy -i -o -r -l -t -title` | The short options are the same |
| `--specie`, `--specieslist file` | `legacy -s -sf` | A name has to be the whole name. In 0.4.9 a part of it is enough |
| `-yaxis_damageplot` | `legacy -yaxis_dp_max` | |
| `-merged`, `--all_mapped_and_merged_reads` | `legacy -only_merged` | |
| `-useall`, `--use_all_reads` | none | Unmapped reads show no damage |
| `-xaxis_histo_id_min`, `-xaxis_histo_id_max`, `-xaxis_histo_length_min`, `-xaxis_histo_length_max` | none | |
| `-version` | `legacy -v` | |

For pipelines in Nextflow, nf-core has the module [`damageprofilerrs/legacy`](https://github.com/nf-core/modules/tree/master/modules/nf-core/damageprofilerrs/legacy), with the inputs and the output `results` of its module `damageprofiler`.

Version 0.4.9 writes to `<output>/<name of the input>/`, and 1.1 and `legacy` write to `<output>/`.

## Files

| DamageProfiler 1.1 and `legacy` | `profile` |
| --- | --- |
| `dmgprof.json` | [`damageprofiler-rs.json`](../json/summary.md), with other keys. MultiQC does not read it yet |
| `misincorporation.txt` | [`counts.tsv`](../profile-output.md#countstsv), or mapDamage's own table with `--emit mapdamage-2.2.3` |
| `5pCtoT_freq.txt`, `3pGtoA_freq.txt`, `5p_freq_misincorporations.txt`, `3p_freq_misincorporations.txt` | [`frequencies.tsv`](../profile-output.md#frequenciestsv) |
| `lgdistribution.txt` | [`lengths.tsv`](../profile-output.md#lengthstsv) |
| `editDistance.txt` | [`edit_distance.tsv`](../profile-output.md#edit_distancetsv) |
| `DNA_composition_sample.txt` | [`composition.tsv`](../profile-output.md#compositiontsv) |
| `DNA_comp_genome.txt` | `reference_composition` in [`damageprofiler-rs.json`](../json/summary.md), of the genome and not of the bases under the reads |
| The plots, as PDF and SVG | [`plots/`](../profile-output.md#plots), as SVG, and [`report.html`](../profile-output.md#report) |
