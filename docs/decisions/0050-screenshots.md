# 0050: Pictures of real output, made by a command

| | |
| --- | --- |
| Status | Accepted on 2026-12-29 |
| Issue | M8-06 |
| Question | How the documentation shows plots, report and MultiQC as the program makes them |
| Code | [`xtask/src/screenshots.rs`](../../xtask/src/screenshots.rs) |

## Decided

- **`cargo xtask screenshots` makes all pictures** from three small public samples: the four plots of `profile`, `report.html`, and MultiQC with the output of `legacy`. The pictures of the help come from `cargo xtask docs` ([decision 0046](0046-command-reference.md)).
- **The plots are the SVG files of the run.** They are the same on every platform, so CI fails if they are out of date.
- **The report and MultiQC are photographed by Chrome without a window.** Such a picture depends on the version of the browser and the fonts of the computer, so CI does not compare it. `sources.tsv` next to the pictures has the checksums of what they show, and `cargo xtask screenshots --check` prints a note when the program writes something else by now. A failure would ask everyone who changes the report for Chrome and MultiQC.
- **Make them again before each release**, so that they show its version.
- **MultiQC has to be the pinned version**, installed or named with `MULTIQC=`. `CHROME=` names another browser. The container would do too, but needs Docker for a picture.
- **The page of MultiQC is changed for the picture**: always light, without its greeting, and without the folder it read, which would show a path of someone's computer.
