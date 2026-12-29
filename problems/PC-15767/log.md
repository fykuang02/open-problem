# PC-15767 technical record

29 December 2026, UTC+8. Selected technical milestones.

* 20:28–20:30. Read the problem and same-problem records, including [#11926](https://github.com/OpenRSI-Foundation/physics-commons/issues/11926) and the [source challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/13607). Reviewed the online model in Dhawan et al. The deleted source is unnecessary here. A last-window two-neighbor obstruction gives an upper bound for every radius.
* 20:33. Read the pinned local-algorithm proof in memory and separated its final-graph neighborhoods from the arrival information used here.
* 20:44. Implemented exact online backward induction for five vertices. Ran `python -I -B -X utf8 check.py`. At edge probability one half the optimal probabilities of accepting three compatible sites were 79/1024 and 59/1024 for radii two and three, both within the analytic bounds.
* 20:44–20:46. Counted late paths for the construction and fresh two-edge connections between present shells for the matching obstruction. Avoided a maximum-degree concentration requirement by restricting the uniform shell calculation to late subsets. Wrote the adaptive-order proof, including the separate estimate on early acceptances. Kept the fixed-degree radius-above-two curve as bounds.

## Reproduction record

- 2026-12-29T20:45:30+08:00 · Checked open and closed Physics Commons issues for PC-15767. Same-problem records include [#13607](https://github.com/OpenRSI-Foundation/physics-commons/issues/13607), [#11926](https://github.com/OpenRSI-Foundation/physics-commons/issues/11926).
- 2026-12-29T12:53:16.821814+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `63745fe2d81453fff212de8593b8df58c95f4061402c6425010a8166087ceadb`
- Saved output SHA-256 `f3f2de17788d8b5b725a2f8025c2ce2f789e07ff1fb6f8b79e27060970cb5b7a`
