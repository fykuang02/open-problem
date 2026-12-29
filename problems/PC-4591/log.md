# PC-4591 research record

29 December 2026, UTC+08. Selected work milestones with private paths and account details omitted.

- 20:28–20:29. Read the problem card, public submission summaries and issue reports. Checked the posing literature on arXiv.
- 20:29–20:33. Inspected prior materials from public pinned repositories. The direct web preview of raw files was unavailable. Public read-only retrieval succeeded for the comparison material. Compared #7041 with fast-cycle power optimization. A frozen average at a prescribed state appears useful for optimizing the ratio of circulation to length. Near-zero length requires a relative error estimate.
- 20:40–20:42. The frozen average construction controls short periods, but does not control all periods at short length. On the equal-gap tree each integrated edge current vanishes, forcing the whole orbit close to one Gibbs state. Combined this with a sign threshold for mean energy. Used `python -B check.py` to compare a two-stroke loop at reference 1.9 with its predicted slope 0.527520848. At period 0.001 the computed ratio was 0.527520839. The slope construction consumes work, so the theorem is stated for circulation.

## Reproduction record

- 2026-12-29T20:45:27+08:00 · Checked open and closed Physics Commons issues for PC-4591. Same-problem records include [#7041](https://github.com/OpenRSI-Foundation/physics-commons/issues/7041).
- 2026-12-29T12:53:14.424043+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `e941f93bd87bd0ea73e1a66b5804120fc4b104c5bf1ec453219a9323e6a0c005`
- Saved output SHA-256 `59e2dea60d30c53a101e7a92b0ffe0ec9c48fd4b7ca91694a0560ad89af53012`
