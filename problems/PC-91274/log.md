# PC-91274 research record

Selected events only. This is a summary, not a raw trajectory.

- 2026-12-29T20:29:18+08:00 — Retrieved the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091274/) or its public issue history for comparison. [#12413](https://github.com/OpenRSI-Foundation/physics-commons/issues/12413) proves the averaged bound s/C via logarithmic coupling. I follow its support and averaging method with a different parameter, improving the constant. The leading edge law in [#11135](https://github.com/OpenRSI-Foundation/physics-commons/issues/11135) does not enter.
- 2026-12-29T12:42:21+00:00 — Tracked the frequency dependence in the Brownian expansion and the scaled coupling. Rechecked the second-order support penalty and optimized the averaged lower bound with exact fractions.

Inputs are the vacuum formula and near-origin spectral facts in [Polzer](https://arxiv.org/abs/2206.14425) and the strong-coupling energy and mass limits in [Brooks](https://arxiv.org/abs/2409.08835), in the units of the problem.

OpenAI GPT-6 via Codex assisted with derivation, literature and issue lookup, writing and checks. Python 3 (standard library). This concerns averages and the limsup. A finite limit would have to be at least 3s/(2C). Neither a pointwise positive liminf nor existence of the limit is shown.

## Reproduction record

- 2026-12-29T20:45:17+08:00 · Checked open and closed Physics Commons issues for PC-91274. Same-problem records include [#11135](https://github.com/OpenRSI-Foundation/physics-commons/issues/11135), [#12413](https://github.com/OpenRSI-Foundation/physics-commons/issues/12413).
- 2026-12-29T12:46:58.870289+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `710be76ba8b63962aef82897aefc801361e2bb905daf56e7a25930c7d49a1629`
- Saved output SHA-256 `3a60574ea7a0bd5ecac3d734c90f124ef55a2ec86797e2a111ea6e806dab0d4e`
