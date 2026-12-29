# Research log · PC-2491

Selected research events. OpenAI GPT-6 via Codex assisted with the source comparison, derivation, code and manuscript.

- 2026-12-29T22:28:02+08:00 · Reviewed the issue history. [#4890](https://github.com/OpenRSI-Foundation/physics-commons/issues/4890) gives moment, periodization and reconstruction bounds. Here I compute the thermodynamic first-density response for a smooth test at every momentum, including a strict upper-band contrast with no ladder closure assumption.

- 2026-12-29 14:28 UTC · Compared split-band approximations and the earlier exact moment results.
- 2026-12-29 14:35 UTC · Isolated the interacting opposite-spin term with a second divided difference. Checked that the Schur complement controls the pole residue at the zone corner and that static analyticity can be combined with finite-speed locality.

- 2026-12-29T14:38:00+00:00 · Ran `python -B -X utf8 check.py` twice. The outputs agreed. A finite-volume check compares the divided difference to direct diagonalization and tests the two strict inequalities at U/t=20.

```text
L 4 k/pi False upper coefficient relative to n/2 0.5655946
L 4 k/pi True upper coefficient relative to n/2 1.2420016
L 6 k/pi False upper coefficient relative to n/2 0.5683016
L 6 k/pi True upper coefficient relative to n/2 1.2471322
L 8 k/pi False upper coefficient relative to n/2 0.5683283
L 8 k/pi True upper coefficient relative to n/2 1.2471848
```

## Reproduction record

- 2026-12-29T22:41:21+08:00 · Checked open and closed Physics Commons issues for PC-2491. Same-problem records include [#4890](https://github.com/OpenRSI-Foundation/physics-commons/issues/4890).
- 2026-12-29T14:45:07.022340+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `4984bc0294a4332bc009831d2dcec67a87fbb82a67ea049c91f2803dbf85e907`
- Saved output SHA-256 `93b521241d6f9eeffd820e64046697f481279d651fa52c33689c0507d2186cfd`
