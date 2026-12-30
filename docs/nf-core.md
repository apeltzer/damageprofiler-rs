# nf-core

There are two modules for [nf-core](https://nf-co.re) pipelines and a patch for [nf-core/eager](https://nf-co.re/eager). They are in [`contrib/nf-core`](https://github.com/apeltzer/damageprofiler-rs/tree/main/contrib/nf-core) and not yet part of nf-core. The modules are proposed there: [`damageprofilerrs/legacy`](https://github.com/nf-core/modules/pull/14651) and [`damageprofilerrs/profile`](https://github.com/nf-core/modules/pull/14653). Until they are merged, copy them from `contrib/nf-core/modules` into the pipeline; they name the Bioconda package and containers of version 1.0.0.

## The modules

| Module | Runs | Take it |
| --- | --- | --- |
| `damageprofilerrs/legacy` | [`legacy`](commands/legacy.md) | in place of the module `damageprofiler` |
| `damageprofilerrs/profile` | [`profile`](commands/profile.md) | for new pipelines |

**`damageprofilerrs/legacy`** has the inputs and the output `results` of nf-core's module `damageprofiler`. To change a pipeline over, change the `include` line and the name of the process. What stands in `ext.args` can stay, `-Xmx` included.

```groovy
include { DAMAGEPROFILERRS_LEGACY } from '../modules/nf-core/damageprofilerrs/legacy/main'

DAMAGEPROFILERRS_LEGACY(ch_bam, ch_fasta, ch_fai, [])
ch_multiqc_files = ch_multiqc_files.mix(DAMAGEPROFILERRS_LEGACY.out.results)
```

The text files and `dmgprof.json` are those of the Java tool. The plots look different, and there is no `DamageProfiler.log`.

**`damageprofilerrs/profile`** takes the alignments with an optional index, and a reference with an optional index:

```groovy
include { DAMAGEPROFILERRS_PROFILE } from '../modules/nf-core/damageprofilerrs/profile/main'

DAMAGEPROFILERRS_PROFILE(
    ch_bam_bai,   // [ meta, bam, bai ], or [ meta, bam, [] ]
    ch_reference, // [ meta2, fasta, fai ], or [ [:], [], [] ]
)
```

| Output | Files |
| --- | --- |
| `json` | [`damageprofiler-rs.json`](json/summary.md) |
| `html` | [`report.html`](profile-output.md#report) |
| `tsv` | [the tables](profile-output.md) |
| `svg` | [the plots](profile-output.md#plots) |
| `compat` | the tables of mapDamage or PMDtools, with `--emit` in `ext.args` |

The kind of library goes into `ext.args`. With the fields that nf-core/eager 3 has for each library:

```groovy
process {
    withName: DAMAGEPROFILERRS_PROFILE {
        ext.args = { "--library ${meta.strandedness == 'single' ? 'ss' : 'ds'} --treatment ${meta.damage_treatment}" }
    }
}
```

MultiQC reads the output of `legacy`, but not yet that of `profile`; a [change to MultiQC](https://github.com/MultiQC/MultiQC/pull/3893) is proposed.

## nf-core/eager

- **Version 3**, in development: with [`eager.patch`](https://github.com/apeltzer/damageprofiler-rs/blob/main/contrib/nf-core/eager.patch), `--damagecalculation_tool damageprofiler` runs this program. The parameters, the folders and the report stay the same. eager made the same change from DeDup to dedup-rs.
- **Version 2** runs DamageProfiler 0.4.9, whose [options and folders differ](migration/damageprofiler.md#options-of-version-049). There is no patch for it.
