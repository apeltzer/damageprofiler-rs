#!/usr/bin/env python3
"""Turns the hyperfine result files into one table, results/throughput.tsv."""
import json
from pathlib import Path

READS = {
    "bam-ancient": 12_528_500,
    "bam-modern": 2_931_500,
    "cram30-modern": 2_931_500,
    "cram31-modern": 2_931_500,
    "cram31-archive-modern": 2_931_500,
    "cram31-noref-ancient": 12_528_500,
    "cram31-modern-scaling": 2_931_500,
}
here = Path(__file__).parent / "results"
rows = ["dataset\tlibrary\tworkers\twall_s\twall_sd_s\tcpu_s\tmillion_reads_per_s\tpeak_rss_mb"]
for label, reads in READS.items():
    for r in json.loads((here / f"{label}.json").read_text())["results"]:
        library, workers = r["name"].split(" workers=")
        s = r["summary"]
        wall = s["time_wall_clock"]
        rows.append(
            f"{label}\t{library}\t{workers}\t{wall['mean']:.3f}\t{wall['stddev']:.3f}\t{s['time_cpu']['mean']:.2f}"
            f"\t{reads / wall['mean'] / 1e6:.2f}\t{s['memory_peak_resident']['mean'] / 1e6:.0f}"
        )
(here / "throughput.tsv").write_text("\n".join(rows) + "\n")
print("\n".join(rows))
