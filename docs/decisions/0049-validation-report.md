# 0049: The validation report is held to the records

| | |
| --- | --- |
| Status | Accepted on 2026-12-29 |
| Issue | M8-05 |
| Question | Where the evidence for the claims of this tool is read, and how it stays right |
| Code | [`docs/validation.md`](../validation.md), [`xtask/src/evidence.rs`](../../xtask/src/evidence.rs) |

## Decided

- **One page has the evidence for all features**: a summary, the known gaps, the pinned tools, how to repeat each comparison, and a section for each feature with what it was compared with, the data, the result and the date. It was a table in the README, whose cells had grown to paragraphs. The README keeps the summary.
- **The page is written by hand, and tests compare its numbers with the records**: the runs, files and date of the record on real data, and the version, build and number of recorded cases of each tool in the manifest. The alternative, a generated page, could not say what a result means. What the sections say of other results is not tested.
- **The register of deviations has every number once, without a gap, and each says what shows it.** Pages and records may name only deviations that are in it.
- **The version policy lists every compatibility mode that a command takes**, with the version of the manifest and the latest release of the original. New releases are looked for by hand before each release of this tool. A scheduled check would fail for reasons that are not in this repository.

## Found

- D-10 still said that there is no option for the kind of library, which there is since M4. D-14 had nothing that shows it.
- The table in the README said that pmd-mask had not been run, and gave 4,055 runs for the comparison between platforms, which are 8,855 by now.
- pmdshodh 0.5.0 was released on 2026-12-28. The comparisons are with 0.4.2, which is not a mode of this tool. The report lists it as a gap.
