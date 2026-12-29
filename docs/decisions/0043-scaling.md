# 0043: How time grows with threads and reads

| | |
| --- | --- |
| Status | Accepted on 2026-12-29 |
| Issue | M7-05 |
| Question | How the tools behave with 1 to 16 threads and with 100,000 to 10 million reads |
| Result | [`benchmarks/results/measurements.jsonl`](../../benchmarks/results/measurements.jsonl) |

## Decided

- **One file and its two subsamples**: Motala12 with 100,000, 1 million and 10 million reads. The series on threads uses the 10 million. The whole file (94.8 million) is not timed: mapDamage would need about 45 minutes for one run.
- **Threads 1, 2, 4, 8 and 16** for the commands of T1 whose tool has an option for them: ours, pmdshodh and metaDMG.
- **The series on size** has our commands, DamageProfiler, mapDamage and metaDMG. PMDtools is left out: it needs about 20 minutes for 10 million reads.
- **CRAM** is timed with the 10 million reads for `legacy` and `profile --emit mapdamage-2.2.3`, one thread each. DamageProfiler 1.1 also reads this file, which was checked with M7-03 and not timed.

The machine is a laptop chip with 12 performance and 4 efficiency cores, so 16 threads are not 16 equal cores.

## Threads

10 million reads, median wall seconds of five runs:

| Command | 1 | 2 | 4 | 8 | 16 | Speed-up |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `legacy` | 4.58 | 2.87 | 1.80 | 0.65 | 0.45 | 10× |
| `profile` | 4.95 | 3.27 | 1.77 | 0.70 | 0.46 | 11× |
| `profile --emit pmdtools-0.60` | 6.39 | 4.68 | 1.78 | 1.03 | 0.58 | 11× |
| `profile --emit mapdamage-2.2.3` | 9.61 | 7.95 | 3.19 | 2.23 | 1.36 | 7.1× |
| pmdshodh | 14.8 | 8.66 | 4.42 | 2.86 | 2.33 | 6.4× |
| metaDMG | 9.69 | 9.71 | 9.73 | 9.59 | 9.61 | 1.0× |

- **metaDMG's `-n` does not make `getdamage` faster** here: it stays on one core.
- **We are weakest at two to four threads.** Each thread either unpacks or counts for the whole run ([0007](0007-speed.md)), and with few threads no whole number of them fits the work. `profile` takes 1.77 s with three threads and with four, and 0.89 s with six and with seven, in two runs each. The work of four threads, spread evenly, would take about 1.4 s.

  Left as it is. Threads that change between the two jobs would close the gap; that is a change of the reading code with tests of its own, not a part of the benchmark.

## Reads

One thread, seconds and peak memory:

| Command | 100,000 | 1 million | 10 million | Memory at 10 million |
| --- | ---: | ---: | ---: | ---: |
| `legacy` | 0.068 | 0.49 | 4.58 | 7 MiB |
| DamageProfiler 1.1 | 2.53 | 6.56 | 46.5 | 4.0 GiB |
| DamageProfiler 0.4.9 | 2.87 | 7.42 | 56.6 | 6.5 GiB |
| `profile --emit mapdamage-2.2.3` | 1.82 | 2.63 | 9.61 | 464 MiB |
| mapDamage | 4.70 | 27.6 | 262 | 213 MiB |

- **Our time is proportional to the reads and our memory is constant.**
- **`profile -r` uses more memory than mapDamage.** It holds the current reference sequence, and human chromosome 1 has 249 million bases. Reading the reference takes 1.7 of the 1.8 s for 100,000 reads. Without `-r`, `profile` takes the bases from the `MD` tags, as `legacy` does, and needs 6 MiB.

## CRAM

`legacy` takes 11.7 s and 1.1 GiB for the CRAM file, against 4.58 s and 7 MiB for the BAM file. The records of a CRAM file are stored as differences from the reference, so both have to be read.
