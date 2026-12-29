# Trial of the benchmark commands

Written by `cargo xtask bench try --record` on 2026-12-29. Every command of [manifest.toml](manifest.toml) ran once on its small input, as a native program on macos-aarch64, ended without an error and wrote the files the manifest names. This shows that the commands work. It is not a measurement.

| Tool | Version | Installed from |
| --- | --- | --- |
| bam2prof | 1.1.3 | source |
| bamUtil | 1.0.15 | package `bamutil`, environment `bamutil` |
| DamageProfiler | 1.1 | package `damageprofiler`, environment `damageprofiler` |
| DamageProfiler | 0.4.9 | package `damageprofiler`, environment `damageprofiler-049` |
| damageprofiler-rs | this repository | source, release build |
| mapDamage | 2.2.3 | package `mapdamage2`, environment `mapdamage` |
| metaDMG-cpp | 0.5.4 | package `metadmg`, environment `metadmg` |
| ngsBriggs | 0.2.0 | source |
| pmd-mask | 0.3.2 | source |
| pmdshodh | 0.4.2 | package `pmdshodh`, environment `pmdshodh` |
| PMDtools | 0.60 | package `pmdtools`, environment `pmdtools` |
| PyDamage | 1.0 | package `pydamage`, environment `pydamage` |

| Task | Command | Tool | Input |
| --- | --- | --- | --- |
| T1 | `t1-legacy` | damageprofiler-rs | `jk2067-chr20-21` |
| T1 | `t1-damageprofiler` | DamageProfiler 1.1 | `jk2067-chr20-21` |
| T1 | `t1-damageprofiler-0.4.9` | DamageProfiler 0.4.9 | `jk2067-chr20-21` |
| T1 | `t1-profile-mapdamage` | damageprofiler-rs | `jk2067-chr20-21` |
| T1 | `t1-mapdamage` | mapDamage 2.2.3 | `jk2067-chr20-21` |
| T1 | `t1-profile-pmdtools` | damageprofiler-rs | `jk2067-chr20-21` |
| T1 | `t1-pmdtools` | PMDtools 0.60 | `jk2067-chr20-21` |
| T1 | `t1-profile` | damageprofiler-rs | `jk2067-chr20-21` |
| T1 | `t1-bam2prof` | bam2prof 1.1.3 | `jk2067-chr20-21` |
| T1 | `t1-pmdshodh` | pmdshodh 0.4.2 | `jk2067-chr20-21` |
| T1 | `t1-metadmg` | metaDMG-cpp 0.5.4 | `jk2067-chr20-21` |
| T2 | `t2-legacy` | damageprofiler-rs | `jk2067-chr20-21` |
| T2 | `t2-damageprofiler` | DamageProfiler 1.1 | `jk2067-chr20-21` |
| T2 | `t2-damageprofiler-default-heap` | DamageProfiler 1.1 | `jk2067-chr20-21` |
| T2 | `t2-profile` | damageprofiler-rs | `jk2067-chr20-21` |
| T2 | `t2-mapdamage` | mapDamage 2.2.3 | `jk2067-chr20-21` |
| T3 | `t3-legacy` | damageprofiler-rs | `jk2067-chr20-21` |
| T3 | `t3-damageprofiler` | DamageProfiler 1.1 | `jk2067-chr20-21` |
| T3 | `t3-profile` | damageprofiler-rs | `jk2067-chr20-21` |
| T3 | `t3-mapdamage` | mapDamage 2.2.3 | `jk2067-chr20-21` |
| T3 | `t3-bam2prof` | bam2prof 1.1.3 | `jk2067-chr20-21` |
| T3 | `t3-metadmg` | metaDMG-cpp 0.5.4 | `jk2067-chr20-21` |
| T3 | `t3-fit` | damageprofiler-rs | `jk2067-chr20-21` |
| T3 | `t3-pydamage` | PyDamage 1.0 | `jk2067-chr20-21` |
| T4 | `t4-fit` | damageprofiler-rs | `jk2067-chr20-21` |
| T4 | `t4-fit-mcmc` | damageprofiler-rs | `jk2067-chr20-21` |
| T4 | `t4-mapdamage` | mapDamage 2.2.3 | `jk2067-chr20-21` |
| T4 | `t4-ngsbriggs` | ngsBriggs 0.2.0 | `jk2067-chr20-21` |
| T4 | `t4-metadmg` | metaDMG-cpp 0.5.4 | `jk2067-chr20-21` |
| T4 | `t4-pydamage` | PyDamage 1.0 | `jk2067-chr20-21` |
| T5 | `t5-rescale` | damageprofiler-rs | `jk2067-chr20-21` |
| T5 | `t5-mapdamage` | mapDamage 2.2.3 | `jk2067-chr20-21` |
| T5 | `t5-rescale-only` | damageprofiler-rs | `jk2067-chr20-21` |
| T5 | `t5-mapdamage-rescale-only` | mapDamage 2.2.3 | `jk2067-chr20-21` |
| T6 | `t6-score` | damageprofiler-rs | `jk2067-chr20-21` |
| T6 | `t6-pmdshodh` | pmdshodh 0.4.2 | `jk2067-chr20-21` |
| T6 | `t6-score-pmdtools` | damageprofiler-rs | `jk2067-chr20-21` |
| T6 | `t6-pmdtools` | PMDtools 0.60 | `jk2067-chr20-21` |
| T6 | `t6-score-reference` | damageprofiler-rs | `jk2067-chr20-21` |
| T6 | `t6-pmdtools-eager` | PMDtools 0.60 | `jk2067-chr20-21` |
| T6 | `t6-score-table` | damageprofiler-rs | `jk2067-chr20-21` |
| T6 | `t6-metadmg` | metaDMG-cpp 0.5.4 | `jk2067-chr20-21` |
| T7 | `t7-trim` | damageprofiler-rs | `jk2067-chr20-21` |
| T7 | `t7-bamutil` | bamUtil 1.0.15 | `jk2067-chr20-21` |
| T7 | `t7-trim-only-damage` | damageprofiler-rs | `jk2067-chr20-21` |
| T7 | `t7-pmd-mask` | pmd-mask 0.3.2 | `jk2067-chr20-21` |

## Outputs compared

Each original against its counterpart. Models are far apart on so few reads; the comparisons on the timed inputs are in the report.

| Command | Counterpart | Has to be the same | Found |
| --- | --- | --- | --- |
| `t1-damageprofiler` | `t1-legacy` | the nine text files and dmgprof.json, byte for byte | 10 of 10 files are the same |
| `t1-damageprofiler-0.4.9` | `t1-legacy` | 5pCtoT_freq.txt and 3pGtoA_freq.txt, apart from the comment lines | 2 of 2 files are the same |
| `t1-mapdamage` | `t1-profile-mapdamage` | misincorporation.txt, dnacomp.txt and lgdistribution.txt, apart from the comment lines and the order of the rows of the last (D-22) | 3 of 3 files are the same |
| `t1-pmdtools` | `t1-profile-pmdtools` | every number of deamination.txt, apart from reads with a deletion and a clip or insertion, whose bases PMDtools pairs wrongly (D-29) | every number is the same |
| `t1-bam2prof` | `t1-profile` | C>T at the 5' end and G>A at the 3' end, the same for merged and single reads; of a pair it counts the 5' end of the first read and the 3' end of the second only | 50 frequencies, largest difference 0.00000 (0.0197 against 0.0197 at 3' position 1 of all) |
| `t1-pmdshodh` | `t1-profile` | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 50 frequencies, largest difference 0.00000 |
| `t1-metadmg` | `t1-profile` | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 50 frequencies, largest difference 0.00000 (0.0035 against 0.0035 at 3' position 15 of all) |
| `t2-damageprofiler` | `t2-legacy` | the nine text files and dmgprof.json, byte for byte | 10 of 10 files are the same |
| `t2-damageprofiler-default-heap` | `t2-legacy` | the nine text files and dmgprof.json, byte for byte | 10 of 10 files are the same |
| `t2-mapdamage` | `t2-profile` | misincorporation.txt, dnacomp.txt and lgdistribution.txt, apart from the comment lines and the order of the rows of the last (D-22) | 3 of 3 files are the same |
| `t3-damageprofiler` | `t3-legacy` | the nine text files and dmgprof.json of every reference, byte for byte | 20 of 20 files are the same |
| `t3-mapdamage` | `t3-profile` | misincorporation.txt, dnacomp.txt and lgdistribution.txt, apart from the comment lines and the order of the rows of the last (D-22) | 3 of 3 files are the same |
| `t3-bam2prof` | `t3-profile` | C>T at the 5' end and G>A at the 3' end of every reference, within the difference of the read filters | 100 frequencies, largest difference 0.00000 (0.0111 against 0.0111 at 5' position 1 of 21) |
| `t3-metadmg` | `t3-profile` | C>T at the 5' end and G>A at the 3' end of every reference, within the difference of the read filters | 100 frequencies, largest difference 0.00000 (0.0013 against 0.0013 at 3' position 7 of 20) |
| `t3-pydamage` | `t3-fit` | the fitted damage of every reference, within the difference of the two models | 20 0.0070 against 0.0135, 21 0.0110 against 0.0114 |
| `t4-mapdamage` | `t4-fit-mcmc` | the posterior means, within the spread of a random chain | delta_d 0.0002 against 0.0001, delta_s 0.1238 against 0.2464, lambda 0.7089 against 0.8348 |
| `t4-ngsbriggs` | `t4-fit` | lambda, delta_d and delta_s, within the confidence intervals of both | delta_d 0.0010 against 0.0000, delta_s 0.0466 against 0.0566, lambda 0.6575 against 0.6143 |
| `t4-metadmg` | `t4-fit` | the amplitude of the decay, within the difference of the two models | amplitude 0.0109 against 0.0110 |
| `t4-pydamage` | `t4-fit` | the amplitude of the decay, within the difference of the two models | all 0.0080 against 0.0128 |
| `t5-mapdamage` | `t5-rescale` | the reads apart from their qualities; the qualities within the spread of a random chain | all 4233 reads are the same |
| `t5-mapdamage-rescale-only` | `t5-rescale-only` | every read with its qualities | all 4233 reads are the same |
| `t6-pmdshodh` | `t6-score` | the reads, apart from those that D-37 and D-64 describe | all 68 reads are the same |
| `t6-pmdtools` | `t6-score-pmdtools` | every read | all 68 reads are the same |
| `t6-pmdtools-eager` | `t6-score-reference` | every read, apart from the tags MD and NM, which samtools calmd writes anew | all 68 reads are the same |
| `t6-metadmg` | `t6-score-table` | a score for every read; the models differ, so the scores are only correlated | correlation 1.000 over 4233 reads |
| `t7-bamutil` | `t7-trim` | every read | all 4233 reads are the same |
| `t7-pmd-mask` | `t7-trim-only-damage` | the number of reads; the lengths masked differ by D-66 and D-67 | of 4233 reads 1279 differ, 0 are only in the original's output and 0 only in ours |
