# PC-90127 research record

29 December 2026, UTC+8. Selected milestones.

* 20:57–21:00. Checked the problem card, recorded community claims and supporting materials. Compared the proposed test with the base restrictions and coupling regimes there.
* 21:00–21:14. Derived the real-field angular envelope and the finite-cover completion. Consulted Watanabe on tree comparisons, coupling monotonicity and strict deletion. The problem card's reference to Cao and Xiao was available but I could not directly check that manuscript.
* 21:14. Ran `python -I -B -X utf8 check.py` on a seven-edge multigraph. The exact tangent separation and partial matching completions passed. Saved `check_output.txt`.
* Derived a finite feasibility criterion from monotone iteration, including the case when the infimum is zero.

The finite checks are illustrative. The paper gives the analytic proof and states where strict comparison remains unresolved.

## Reproduction record

- 2026-12-29T21:11:42+08:00 · Checked open and closed Physics Commons issues for PC-90127. Same-problem records include [#12398](https://github.com/OpenRSI-Foundation/physics-commons/issues/12398), [#4269](https://github.com/OpenRSI-Foundation/physics-commons/issues/4269), [#2077](https://github.com/OpenRSI-Foundation/physics-commons/issues/2077), [#2271](https://github.com/OpenRSI-Foundation/physics-commons/issues/2271), [#1709](https://github.com/OpenRSI-Foundation/physics-commons/issues/1709).
- 2026-12-29T13:15:59.766274+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `aa1dd263b771a7f956db681d70ad55eef95dca474e39f42cd870925cfd89e859`
- Saved output SHA-256 `2839992f36a8be7fb8db060187c9681ddbbc27d3249ca8a69459fc8661680352`
