# Research record for PC-4547

Feng-Yuan Kuang (Huazhong University of Science and Technology). Research assistance by OpenAI GPT-6 in Codex. Selected events only.

- 2026-12-29 14:27:45 UTC · Retrieved the open and closed issue search. [#4385](https://github.com/OpenRSI-Foundation/physics-commons/issues/4385) and [#4389](https://github.com/OpenRSI-Foundation/physics-commons/issues/4389) compare finite spin chains. I adopt the mode and half-height conventions of [#4389](https://github.com/OpenRSI-Foundation/physics-commons/issues/4389). Its tunable probe and two-mode examples leave open whether a fixed microscopic density in one local random model has a genuinely nonconcentrating joint limit. I prove this for the stated barrier description.
- 2026-12-29 14:30 UTC · Identified the inverse Laplacian representation and the need for separate endpoint data. Checked reflecting versus Dirichlet normalizations and tested nearly orthogonal end barriers at four mass ratios.
- 2026-12-29 14:37:06 UTC · Prepared the note and ran `python -B -X utf8 check.py`. The check verifies the inverse Laplacian and diagonal resolvent identities and tests the two-atom approximation at ramp tolerance one. The limiting distribution statements follow analytically. The output is saved in [check_output.txt](check_output.txt).

## Reproduction record

- 2026-12-29T22:41:15+08:00 · Checked open and closed Physics Commons issues for PC-4547. Same-problem records include [#4385](https://github.com/OpenRSI-Foundation/physics-commons/issues/4385), [#4389](https://github.com/OpenRSI-Foundation/physics-commons/issues/4389).
- 2026-12-29T14:45:06.357660+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `8e57e4bb2d373101e679703a1a06508c15ae1f2472625d79e2433673a7f4b653`
- Saved output SHA-256 `1bdff307cb93100f3eb350b65f5e66eb31d7ee0e3676ef98ebaef550949158bc`
