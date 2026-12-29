# damageprofiler-rs

`damageprofiler-rs` measures the damage of ancient DNA in aligned reads: how often a `C` is read as a `T` towards the ends of the molecules, how long the molecules are, and how much they differ from the reference. It can also estimate the damage model, score single reads, lower the qualities of damaged bases and trim them.

!!! warning "Early development"
    There is no release yet. Use DamageProfiler, mapDamage2 or PMDtools for real work until one says otherwise. [Deviations](deviations.md) lists every known difference from those tools.

## Which command

| You want to | Command | Instead of |
| --- | --- | --- |
| See the damage of a sample, as tables, plots and a report | `profile` | DamageProfiler, mapDamage2, `pmdtools --deamination` |
| Replace DamageProfiler 1.1 in a pipeline without changing anything else | `legacy` | DamageProfiler |
| Estimate the parameters of the damage model, or test each reference for damage | `fit` | mapDamage2, PyDamage |
| Find reads that are likely ancient | `score` | PMDtools |
| Lower the qualities of bases that may be damaged | `rescale` | `mapDamage --rescale` |
| Mask or clip the ends of reads | `trim` | `bam trimBam`, pmd-mask |
| Draw the plots and the report again with other options | `report` | |

## Start here

1. [Install the program](installing.md).
2. Follow [A single genome](tutorials/single-genome.md), which takes a few minutes and downloads half a megabyte.
3. Continue with the tutorial for your data:
    - [Many references](tutorials/many-references.md), such as a metagenome
    - [UDG and single-stranded libraries](tutorials/library-types.md)
    - [Rescaling base qualities](tutorials/rescaling.md) before calling variants
    - [Finding ancient reads](tutorials/pmd-filtering.md) by their PMD score

If you know one of the original tools, start with the guide that maps its options and files: [DamageProfiler](migration/damageprofiler.md), [mapDamage2](migration/mapdamage.md), [PMDtools](migration/pmdtools.md).

The pages under *Commands* list [every option](commands/index.md), those under *Output* [every file](files.md) and column.
