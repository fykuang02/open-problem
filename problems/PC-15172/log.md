# PC-15172 technical record

29 December 2026, UTC+8. Selected research and validation milestones, with machine-specific paths omitted.

* 20:28–20:29. Inspected the problem and accepted index using `python -B -X utf8` and checked the all-state same-problem issue list. The latest universal constant in [#2726](https://github.com/OpenRSI-Foundation/physics-commons/issues/2726) was six.
* 20:32–20:34. Read the pinned proof of #2726 in memory, including its failed single-edge test. Checked the local occupancy literature linked in the note. Investigated the loss and gain estimates near seven.
* 20:34–20:36. A floating-point scan of the original two-sector inequalities failed at seven. Tested multiple-blocker gains and the full-prefix linear-fractional relaxation. The estimate retaining six sectors and a pooled tail supported a three-quarter reverse reservation.
* 20:37. Implemented `check.py`. Ran `python -I -B -X utf8 check.py`. All 12,000 outer cells passed, with 175 degree intervals and certified slack at least 331/5000.
* 20:38. Wrote out the conditional injection, budget, treatment of the small-center range and rational interval specification. The finite certificate proves just the scalar step.

## Reproduction record

- 2026-12-29T20:45:30+08:00 · Checked open and closed Physics Commons issues for PC-15172. Same-problem records include [#2726](https://github.com/OpenRSI-Foundation/physics-commons/issues/2726).
- 2026-12-29T12:53:16.701569+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `0ad8b96f5161870d301da9671312ebfb6b777345c51e8bb2a7b0aef227b8b8e8`
- Saved output SHA-256 `225529fc394912d3845f9fe945e77ff9fa1a1d86ce99527b6d582c95ae79b935`
