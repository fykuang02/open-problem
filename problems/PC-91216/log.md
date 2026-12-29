# PC-91216 research record

Selected events only. This is a summary, not a raw trajectory.

- 2026-12-29T20:57:37+08:00 — Retrieved the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091216/) or its public issue history for comparison. I use the spectral definition of [#10904](https://github.com/OpenRSI-Foundation/physics-commons/issues/10904). [#11836](https://github.com/OpenRSI-Foundation/physics-commons/issues/11836) gives exact finite cells and operator identities. [#12473](https://github.com/OpenRSI-Foundation/physics-commons/issues/12473) studies k tending to infinity at fixed ℓ. Here ℓ grows with k fixed.
- 2026-12-29T13:03:24+00:00 — Derived the discrete compactness bound for the singular inverse moment. Compared Laplace transforms of normalized Airy densities. Tested Jacobi truncations against three continuum moments and checked the factor from b to a.

For background on Josephson step boundaries see [the Heun monodromy analysis](https://arxiv.org/abs/1609.00244) and [the entire-solution approach](https://arxiv.org/abs/1509.01725). The proof starts directly from the half-line problem.

OpenAI GPT-6 via Codex assisted with derivation, literature and issue lookup, writing and checks. Python 3 with NumPy and SciPy. This covers a growing interval of a at large step label with closure index fixed. The constants are existential. Arbitrary positive a, finite intermediate labels and simultaneous growth of both indices remain open.

## Reproduction record

- 2026-12-29T21:11:32+08:00 · Checked open and closed Physics Commons issues for PC-91216. Same-problem records include [#12473](https://github.com/OpenRSI-Foundation/physics-commons/issues/12473), [#11836](https://github.com/OpenRSI-Foundation/physics-commons/issues/11836), [#10904](https://github.com/OpenRSI-Foundation/physics-commons/issues/10904).
- 2026-12-29T13:12:20.339787+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `5c77a81b400a730f87bcfdb4e66c6668e1583d8870213497b9b1656df008015e`
- Saved output SHA-256 `11209c7caefa8ba63b9fcf09600b018c81ba82abcb7cba288cb9d64c4030ed6b`
