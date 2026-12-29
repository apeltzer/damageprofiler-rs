# Upstream version policy

An equivalence claim is about one version of one tool. This page says which versions are targeted and what happens when upstream changes. The results are in the [validation report](validation.md).

## Targets

| Tool | Version | Compatibility mode | Latest release on 2026-12-29 |
| --- | --- | --- | --- |
| DamageProfiler | 1.1 (the release jar, not the git tag) | `legacy --compat dp-1.1` | 1.1, of 2020 |
| mapDamage2 | 2.2.3 | `profile --emit mapdamage-2.2.3`, `fit --emit mapdamage-2.2.3`, `rescale --compat mapdamage-2.2.3` | 2.2.3, of 2025 |
| PMDtools | 0.60 (the tag) | `profile --emit pmdtools-0.60`, `score --compat pmdtools-0.60` | 0.60, of 2018 |
| bamUtil | 1.0.15 | `trim --compat bamutil-1.0.15` | 1.0.15 |

Each is pinned by the digest of its container in [reference-tools/manifest.toml](../reference-tools/manifest.toml), with the version of Java, R or Python in it. Other tools there, such as pmdshodh and PyDamage, are compared with but have no mode.

## Rules

1. **A mode name contains the version it reproduces.** `dp-1.1` will always mean DamageProfiler 1.1. A mode is never retargeted.
2. **A new upstream release gets a new mode** if its output differs from the pinned version and users need it. The old mode stays.
3. **Upstream patch releases are re-validated** by rerunning the golden-file generation against the new version. If every output is unchanged, the new version is added to the list of versions the mode is valid for. If anything changed, rule 2 applies.
4. **Upstream bug fixes are not adopted silently.** A fix that changes output is a deviation from the pinned version and is recorded in [deviations.md](deviations.md); native mode may already behave like the fix.
5. **A scheduled job regenerates the golden files** from the pinned containers and fails if they drift, which catches a container that changed under the same tag.
6. **Unmaintained originals.** DamageProfiler and PMDtools have had no release since 2020. If either resumes, rules 2 and 3 apply as for any other release.
7. **New releases are looked for before each release of this tool**, by hand. The date goes into the table above.

## What a validation record contains

For every claim: tool and version, container digest, exact command line of the original and of this tool, dataset with checksum, date, and the comparison result. Records live in the repository next to the golden files, not in release notes or blog posts.
