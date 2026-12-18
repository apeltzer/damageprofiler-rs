# I/O library spike (M0-08)

Compares noodles and rust-htslib on BAM throughput and CRAM 3.0/3.1 correctness. The outcome, the method and the commands to reproduce it are in [docs/decisions/0001-hts-library.md](../../docs/decisions/0001-hts-library.md).

This package is not a member of the workspace and has its own lock file. It is kept as the record of that decision and is not maintained beyond it.

| File | Purpose |
| --- | --- |
| `prepare.sh` | Downloads the inputs, checks their SHA-256, derives the BAM and CRAM files into `data/cache/io-spike` |
| `src/lib.rs` | The sink both decoders feed |
| `src/bin/spike-noodles.rs`, `src/bin/spike-htslib.rs` | One decoder per library; `spike-noodles` also holds the parallel CRAM prototype |
| `correctness.sh` | Compares both decoders with `samtools view` |
| `codecs.sh` | Lists the compression methods the CRAM files contain |
| `bench.sh`, `summarise.py` | Timing with hyperfine and the summary table |
| `results/` | The measured results the decision record quotes |
