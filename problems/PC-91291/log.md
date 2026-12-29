# PC-91291 research record

Selected events only. This is a summary, not a raw trajectory.

- 2026-12-29T20:29:15+08:00 — Retrieved the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091291/) or its public issue history for comparison. I use the layer identity and amplitude bounds of [Zhang and Cui, #11607](https://github.com/OpenRSI-Foundation/physics-commons/issues/11607) and the positive Bessel mixture of [#13052](https://github.com/OpenRSI-Foundation/physics-commons/issues/13052). The new step retains the diagonal variance while summing negative transfer modes, which controls the slope across activity scales.
- 2026-12-29T12:39:52+00:00 — Recomputed the connected diagonal subtraction and the signed geometric series. Tested the transfer identity and low-order matching moments, then separated the proof of the bulk slope from the mixture-dependent criterion.

See [Taggi](https://arxiv.org/abs/1909.06558) for dimer order and [Abért et al.](https://arxiv.org/abs/1405.6740) for matching measures and the self-avoiding walk tree representation.

OpenAI GPT-6 via Codex assisted with derivation, literature and issue lookup, writing and checks. Python 3 (standard library). The comparison of the finite zero-activity amplitude from below with the thermodynamic slope remains unproved. The unconditional regime Lt → ∞ leaves intermediate scales.

## Reproduction record

- 2026-12-29T20:45:17+08:00 · Checked open and closed Physics Commons issues for PC-91291. Same-problem records include [#13052](https://github.com/OpenRSI-Foundation/physics-commons/issues/13052), [#11607](https://github.com/OpenRSI-Foundation/physics-commons/issues/11607).
- 2026-12-29T12:46:58.826447+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `4248d807093501f2ccd9ba7b35c2bfdb23efa0a11e8881a158a2e80c4e0f630c`
- Saved output SHA-256 `d1f12b764b7f8db310d3987a662dd442a594e41ab9bc1d22bfe93d1000b07659`
