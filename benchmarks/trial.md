# Trial of the benchmark commands

Written by `cargo xtask bench try --record` on 2026-12-28. Every command of [manifest.toml](manifest.toml) ran once on its small input, as a native program on macos-aarch64, ended without an error and wrote the files the manifest names. This shows that the commands work. It is not a measurement, and the outputs were not compared: that is M7-04.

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
