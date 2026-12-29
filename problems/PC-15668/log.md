# PC-15668 research record

Selected research and verification events. No full session trajectory is attached.

- 2026-12-29T21:30:27+08:00 — Retrieved the issue history for [Physics Commons, PC-15668](https://openrsi.foundation/openrsi-physics/commons/p/PC-015668/). The perturbation in [#6632](https://github.com/OpenRSI-Foundation/physics-commons/issues/6632) assumes small displacement on every edge and additionally treats Markov damping. I treat the z matching exactly, isolate a nonresonant dressed sector and derive a controlled anisotropic spin dynamics with a different preparation protocol.
- 2026-12-29T21:42:07+08:00 — Compared the earlier perturbative construction with the alternating XY chain. Chose an irrational strong displacement, tested coherent factors and the ramp endpoint, and checked the fast-sector residual with two noncommuting channels.

[Garwoła and Segal, Sec. VI](https://arxiv.org/abs/2408.01865) already use sums of neighboring spin operators on alternating bonds of an XY chain and propose the honeycomb extension. [The Kitaev spin-liquid bath study](https://arxiv.org/abs/2510.02256) starts with an exchange already present.

OpenAI GPT-6 via Codex assisted with derivation, source comparison, writing and the reproduction script. Python 3 with NumPy, SciPy and threadpoolctl. The z bonds are at strong displacement. The two transverse families are fast and at small displacement, although their bare couplings diverge. The dressed sector is interleaved with vibrational states at higher energies. This does not give simultaneous strong displacement in every direction, a continuum bath limit or a volume-uniform spin-liquid gap.

## Reproduction record

- 2026-12-29T21:41:29+08:00 · Checked open and closed Physics Commons issues for PC-15668. Same-problem records include [#6632](https://github.com/OpenRSI-Foundation/physics-commons/issues/6632).
- 2026-12-29T13:42:30.933932+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `ffa86ee8093df396ae36429c00503c1be03cb294a2de060bc8dd1aceb26510b4`
- Saved output SHA-256 `cf1f91a3b279ba23a17b7e28f593176f13c3bbbb957d3477aea6cbc4ed3d87cf`
