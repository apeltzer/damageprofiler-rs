# Test and benchmark data

Every dataset the tests and benchmarks use is named in [data/datasets.toml](../data/datasets.toml): what it is, where it comes from, how large it is and the checksum a download must have. No data is stored in this repository or by this project. Files are downloaded from their original source, mostly the European Nucleotide Archive, and verified.

```sh
cargo xtask data list                      # every dataset with tier, state and size
cargo xtask data check                     # validate the manifest
cargo xtask data fetch                     # download and verify the medium tier, about 365 MB
cargo xtask data fetch --large motala12    # download one large dataset
```

Downloads go to `data/cache/datasets/<id>/`, which git ignores. A file that is already there is verified and not downloaded again; a file that does not match the manifest is an error and is never overwritten silently.

## Three tiers

| Tier | Where | Used for |
| --- | --- | --- |
| Fixtures | `tests/fixtures`, committed, written by the scripts next to them | Golden cases: one behaviour per file, a few dozen reads |
| Medium | Downloaded, 17 kB to 318 MB per file, ready to use | Differential tests against the original tools on real data; the small benchmark |
| Large | Downloaded on demand, up to 51 GB | The benchmark of M7 and the tests that need scale |

Eight of the ten large datasets are raw reads and have to be mapped before use. The manifest marks them `needs-preparation` and names the recipe, which follows the commands of the DamageProfiler paper's supplement. Mapping, and the checksums of the mapped files, are part of M7-03.

## Which dataset covers which part of the matrix

The matrix is in [PLAN.md](../PLAN.md), section 10.

| Axis | Value | Dataset |
| --- | --- | --- |
| Organism | Ancient human genome | `jk2067`, `motala12`, `loschbour` |
| | Bacterial pathogen | `jorgen533` (*M. leprae*), `post6-udg-half` (*Y. pestis*) |
| | Large plant genome | `barley-tu1117` |
| | Mitochondrial capture | `tu7`, `jk2134`, `jk2134-ena`, `jk2782-mammoth-mt`, `jk2802-mammoth-mt` |
| | Metagenome with many references | `calculus-b61`; a million contigs is built synthetically |
| | Modern sample without damage | `hg00096-chr20` |
| Library | Double-stranded, no UDG | `jorgen533` (run ERR1884000), `jk2782-mammoth-mt` |
| | Double-stranded, UDG-half | `post6-udg-half`, `post6-udg-half-two-colour` |
| | Double-stranded, full UDG | `jorgen533` (run ERR1884001), `jk2067`, `jk2802-mammoth-mt` |
| | Single-stranded | **None yet**; simulated data only |
| Reads | Merged pairs | `jk2134-ena`, and every paired dataset after merging |
| | Unmerged pairs | `hg00096-chr20`, `post6-udg-half-two-colour` mapped without merging |
| | Single-end | `jk2067`, `motala12`, `post6-udg-half` |
| Platform | Illumina four-colour | Most datasets |
| | Illumina two-colour | `post6-udg-half-two-colour`, `barley-tu1117` |
| | Not Illumina | `tumat-wolf-bgiseq` (BGISEQ-500) |
| Mapper | bwa aln, bwa mem, bowtie2, minimap2 with `=`/`X` | `jk2134` with the four commands of the paper |
| | bwa mem, minimap2 and STAR on modern data, as the files come | `modern-bwa-mem`, `modern-bwa-mem-duplicates`, `sarscov2-minimap2`, `modern-star-rna` (`N` operators) |
| | MALT, strobealign, mapAD, circularmapper | `jk2134-ena` appears to be realigned around the circular origin, going by its file name and clipping; the others are produced in M7-03 |
| Format | BAM; CRAM 3.0 and 3.1 | Every dataset; CRAM 3.0 conversions of `jk2782-mammoth-mt`, of chromosome 21 of `jk2067` and of `hg00096-chr20`, which are derived files of `runs.toml`. DamageProfiler 1.1 does not read CRAM 3.1, so that version has no run against it |
| Size | Very large; more than 2^31 records | `loschbour`; `jk2067` replicated as a stream by `cargo xtask scale`, with the result in [tests/scale/record.md](../tests/scale/record.md); `loschbour` replicated as a file, for the benchmarks |

Format variants and edge cases that need a hand-built input (IUPAC codes, hard clips, truncated files, a header without reads) are fixtures, not downloads.

## What is compared with DamageProfiler 1.1 so far

The differential runs of [tests/differential/runs.toml](../tests/differential/runs.toml) use the medium tier, which is every dataset that is ready without mapping. Their result is in [tests/differential/record.md](../tests/differential/record.md). They cover:

- ancient human shotgun data, two mitochondrial captures with and without UDG treatment, and a modern genome;
- single-end reads, merged pairs and unmerged pairs;
- bwa aln, bwa mem, minimap2 and STAR;
- SAM, BAM and CRAM 3.0, reads with `MD` tags and reads whose bases come from a FASTA file, soft clips, hard clips, `N` operators, secondary alignments, flagged duplicates, reads longer than 100 bases, coordinate order and name order;
- from 197 to 2.9 million reads per file.

Not compared on real data yet, because the files have to be mapped or written first (M7-03): a bacterial pathogen, a plant genome, a metagenome, UDG-half and single-stranded libraries, two-colour chemistry and BGISEQ data, bowtie2, MALT, strobealign, mapAD, CRAM files of other writers than samtools, and inputs of several gigabytes. Each becomes an entry in `runs.toml` when its file exists.

## The paper's five benchmark files

The DamageProfiler paper timed three tools on five samples (Table S1 of its supplement). All five are in the manifest with the figures the paper reports, so the new benchmark can be set next to the published one. They are not all the same files:

| Sample | What the archive holds | Same file as in the paper? |
| --- | --- | --- |
| TU7 | Raw reads | No; mapped again with the paper's recipe |
| JK2134 | A mapped file with more reads than the paper's, and the reads of that file | No |
| Jorgen533 | Four runs; the paper does not say which it used | No |
| Motala12 | A mapped file of 7.3 GB; the paper's was 5.5 GB | No |
| Loschbour | A mapped file of 50.7 GB, the size the paper gives | Very probably |

The research notes, [section 9](research/reference-tools.md), have the details.

## What is missing

- **A single-stranded library**, with and without UDG treatment. No public run was found whose archive metadata states a single-stranded preparation. It needs an accession whose publication documents the protocol. Until one is added, single-stranded behaviour is tested on simulations only, and the documentation will say so.
- Library treatment for `barley-tu1117` and the relation between the two runs of `tumat-wolf-bgiseq` are not stated in the archive and are taken from the publications when the data is prepared.

## Adding a dataset

Add a `[[dataset]]` entry, run `cargo xtask data check`, then `cargo xtask data fetch <id>` to prove that the address and checksum are right. Give `strandedness` and `udg` only if a source states them, and name that source in `library_source`. Credit the publication in [CREDITS.md](../CREDITS.md) in the same change.
