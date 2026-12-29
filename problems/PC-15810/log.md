# PC-15810 research record

Selected research and verification events. No full session trajectory is attached.

- 2026-12-29T21:30:27+08:00 — Retrieved the issue history for [Physics Commons, PC-15810](https://openrsi.foundation/openrsi-physics/commons/p/PC-015810/). The elongated rectangles of [#8543](https://github.com/OpenRSI-Foundation/physics-commons/issues/8543) and the shape correction [#10186](https://github.com/OpenRSI-Foundation/physics-commons/issues/10186) motivate the aspect-ratio assumption. This argument uses it to convert physical decay into decay in the boundary metric, including for genuinely coupled positive vertex weights.
- 2026-12-29T21:36:43+08:00 — Derived the filtered commutator estimate for compressed lifts. Enumerated all boundary strings and internal choices on a 2 by 3 patch and checked flip ratios and cyclic reconstruction. Fixed the test to leave each reference bit unchanged when its target is zero and reran.

I use the finite-range [Lieb–Robinson estimate](https://arxiv.org/abs/math-ph/0506030). For the complementary implication via approximate factorization see [Kastoryano, Lucia and Pérez-García](https://arxiv.org/abs/1709.07691), [Pérez-García and Pérez-Hernández](https://arxiv.org/abs/2004.10516) and [a boundary response criterion](https://arxiv.org/abs/2609.27993).

OpenAI GPT-6 via Codex assisted with derivation, source comparison, writing and the reproduction script. Python 3 with NumPy. This is the necessity direction with open-region gaps, exact ground images and bounded local lifts. It includes uniformly conditioned single-site injective tensors with diagonal local Grams. General entangled boundary eigenbases, topological restrictions and a gap only on a closed surface remain open here.

## Reproduction record

- 2026-12-29T21:41:26+08:00 · Checked open and closed Physics Commons issues for PC-15810. Same-problem records include [#8543](https://github.com/OpenRSI-Foundation/physics-commons/issues/8543), [#10186](https://github.com/OpenRSI-Foundation/physics-commons/issues/10186).
- 2026-12-29T13:42:28.797788+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `defe868d2bb3a31b1afcd32fc603379d8a11ae8a47fd43e3ad02315502788584`
- Saved output SHA-256 `7d88e1154a10bbfc08b9ebd0089cb093d3e5ac2626d9e3a775cb8fbebbc61c03`
