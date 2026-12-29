# PC-91275 research record

Selected events only. This is a summary, not a raw trajectory.

- 2026-12-29T20:29:18+08:00 — Retrieved the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091275/) or its public issue history for comparison. [Zhang and Cui, #11166](https://github.com/OpenRSI-Foundation/physics-commons/issues/11166) obtained a separation error O(N⁻¹ᐟ⁴). I use their binding and insertion argument and the stronger intermediate estimates of [#12618](https://github.com/OpenRSI-Foundation/physics-commons/issues/12618). The earlier pair analysis includes [#9348](https://github.com/OpenRSI-Foundation/physics-commons/issues/9348) and [#9979](https://github.com/OpenRSI-Foundation/physics-commons/issues/9979).
- 2026-12-29T12:44:36+00:00 — Extracted the weighted hypothesis from the prior estimate before its last absorption. Compared the open-coordinate equation with the face law and checked the one-orbital projection and separation algebra. Kept the singular energy identification open.

See [the weighted estimates, equations (6)–(12)](https://github.com/yuema137/physics-commons-tasks/blob/b94e4366f784734a015d46ed863a4725f354ccb5/results/pc-091275-impurity-residual/PC-91275.md), [the separation trial](https://github.com/DelicateNorman/resonant-impurity-energy/blob/1b4d31e9483bb292a540c5d76e2daeebd6e0df8d/proof.md) and [Yoshida et al.](https://arxiv.org/abs/1807.09948) for physical context.

OpenAI GPT-6 via Codex assisted with derivation, literature and issue lookup, writing and checks. Python 3 (standard library). The result depends on the indicated earlier estimates under review, not merely on bounded residual energy. Norm compactness does not identify the singular corner energy or prove convergence of the residual.

## Reproduction record

- 2026-12-29T20:45:20+08:00 · Checked open and closed Physics Commons issues for PC-91275. Same-problem records include [#11166](https://github.com/OpenRSI-Foundation/physics-commons/issues/11166), [#12618](https://github.com/OpenRSI-Foundation/physics-commons/issues/12618).
- 2026-12-29T12:46:58.911685+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `e9c4ca4eab6e21e8b852a1293991b92386a4dfda4fa0f02ed4a7957d71c01c03`
- Saved output SHA-256 `95d3e6250c123194bcfd78088a1040370a09f12664fad399d3088c0a159fc33f`
