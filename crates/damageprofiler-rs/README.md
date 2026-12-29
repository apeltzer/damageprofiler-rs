# damageprofiler-rs

Damage patterns of ancient DNA from SAM, BAM and CRAM files: a Rust rewrite of [DamageProfiler](https://github.com/Integrative-Transcriptomics/DamageProfiler) that also covers what [mapDamage2](https://github.com/ginolhac/mapDamage) and [PMDtools](https://github.com/pontussk/PMDtools) offer. It is a single program and needs no Java, R or Python.

```sh
damageprofiler-rs profile -i sample.bam -o results/
```

This writes tables, plots and an HTML report into `results/`.

| Command | What it does |
| --- | --- |
| `profile` | Counts substitutions, fragment lengths, edit distances and base composition, with tables, plots and a report |
| `legacy` | Takes the command line of DamageProfiler 1.1 and writes its files |
| `report` | Draws the plots and the report again |
| `fit` | Estimates the damage model, and tests each reference for damage |
| `score` | Gives each read its PMD score, and keeps those above a threshold |
| `rescale` | Lowers the qualities of bases that may be damaged |
| `trim` | Masks or clips the ends of reads |

`damageprofiler-rs COMMAND --help` lists the options.

- [Installing](https://github.com/apeltzer/damageprofiler-rs/blob/main/docs/installing.md)
- [Documentation and tutorials](https://github.com/apeltzer/damageprofiler-rs/blob/main/docs/index.md)
- Coming from [DamageProfiler](https://github.com/apeltzer/damageprofiler-rs/blob/main/docs/migration/damageprofiler.md), [mapDamage2](https://github.com/apeltzer/damageprofiler-rs/blob/main/docs/migration/mapdamage.md) or [PMDtools](https://github.com/apeltzer/damageprofiler-rs/blob/main/docs/migration/pmdtools.md)
- [Known differences from these tools](https://github.com/apeltzer/damageprofiler-rs/blob/main/docs/deviations.md)
- [How it was validated](https://github.com/apeltzer/damageprofiler-rs/blob/main/docs/validation.md)

The licence is the GNU General Public License, version 3 or later. The methods and tools it builds on are listed in [CREDITS.md](https://github.com/apeltzer/damageprofiler-rs/blob/main/CREDITS.md).
