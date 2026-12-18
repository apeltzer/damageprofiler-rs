# Credits

damageprofiler-rs is a reimplementation. The ideas, methods and file formats belong to the authors below. If you use this tool, cite the original tool whose function you used in addition to this project.

## Tools this project reimplements

| Tool | What is reimplemented | Version targeted | Licence | Reference |
| --- | --- | --- | --- | --- |
| [DamageProfiler](https://github.com/Integrative-Transcriptomics/DamageProfiler) | Command line, damage, length and edit-distance tables, `dmgprof.json` | 1.1 | GPL-3.0 | Neukamm J, Peltzer A, Nieselt K. DamageProfiler: fast damage pattern calculation for ancient DNA. *Bioinformatics* 37(20):3652-3653, 2021. doi:[10.1093/bioinformatics/btab190](https://doi.org/10.1093/bioinformatics/btab190) |
| [mapDamage2](https://github.com/ginolhac/mapDamage) | Misincorporation and composition tables, the Bayesian damage model, base-quality rescaling | 2.2.3 | MIT | Jónsson H, Ginolhac A, Schubert M, Johnson PLF, Orlando L. mapDamage2.0: fast approximate Bayesian estimates of ancient DNA damage parameters. *Bioinformatics* 29(13):1682-1684, 2013. doi:[10.1093/bioinformatics/btt193](https://doi.org/10.1093/bioinformatics/btt193) |
| [PMDtools](https://github.com/pontussk/PMDtools) | The post-mortem damage score, damage tables by CpG context | 0.60 | GPL-3.0 | Skoglund P, Northoff BH, Shunkov MV, Derevianko AP, Pääbo S, Krause J, Jakobsson M. Separating endogenous ancient DNA from modern day contamination in a Siberian Neandertal. *PNAS* 111(6):2229-2234, 2014. doi:[10.1073/pnas.1318934111](https://doi.org/10.1073/pnas.1318934111) |

The damage model used by mapDamage2 goes back to Briggs AW et al. Patterns of damage in genomic DNA sequences from a Neandertal. *PNAS* 104(37):14616-14621, 2007. doi:[10.1073/pnas.0704665104](https://doi.org/10.1073/pnas.0704665104)

## Tools whose methods are planned for later milestones

These are named here so the credit exists before the code does. Each entry gets its full citation and the version compared against when the feature is implemented.

| Tool | Planned use |
| --- | --- |
| [PyDamage](https://github.com/maxibor/pydamage) | Per-reference damage fit with a likelihood-ratio test |
| [metaDMG](https://github.com/metaDMG-dev/metaDMG-cpp) | Beta-binomial damage fit |
| [ngsBriggs](https://github.com/RAHenriksen/ngsBriggs) | Maximum-likelihood estimation of the Briggs parameters |
| [bamUtil trimBam](https://github.com/statgen/bamUtil) | End trimming behaviour |
| [pmd-mask](https://github.com/MaelLefeuvre/pmd-mask) | Frequency-threshold masking |

## Tools used for testing and benchmarking

[gargammel](https://github.com/grenaud/gargammel) for simulated data with known damage; [bam2prof](https://github.com/grenaud/bam2prof) and [pmdshodh](https://github.com/dpatel511/pmdshodh) as benchmark comparisons; [MultiQC](https://github.com/MultiQC/MultiQC) for downstream compatibility checks.

## Guidance

The project follows the principles at [rewrites.bio](https://rewrites.bio/).
