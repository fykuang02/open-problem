# PC-91001 research record

Selected events only. This is a summary, not a raw trajectory.

- 2026-12-29T20:57:37+08:00 — Retrieved the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091001/) or its public issue history for comparison. I use the integral exponential and logarithmic separation of [Zhang and Cui, #8971](https://github.com/OpenRSI-Foundation/physics-commons/issues/8971). [#10808](https://github.com/OpenRSI-Foundation/physics-commons/issues/10808) handles 18 common-shift tests and [#12459](https://github.com/OpenRSI-Foundation/physics-commons/issues/12459) excludes trinomials in two orders. The multivariate independence in [#10813](https://github.com/OpenRSI-Foundation/physics-commons/issues/10813) precedes the isotropic restriction. Here orders can vary independently and degrees can have any fixed bounds.
- 2026-12-29T13:01:49+00:00 — Compared the common-shift and trinomial exclusions. Applied the finite-rank unit-equation theorem to coefficient minors and checked the distinction between a circuit and an arbitrary multiple. Reproduced the finite ray tests.

I use the finite-rank unit-equation theorem of [Evertse, Schlickewei and Schmidt](https://annals.math.princeton.edu/2002/155-3/p04). See the [isotropic question in Section 8.2](https://arxiv.org/abs/2612.38610v1) and the [source of the pressure integrality and separation inputs](https://github.com/DelicateNorman/ising-cold-pressure/blob/5ae6f33d8b97a97c93503098ab7c8fad5ccab5f7/proof.md).

OpenAI GPT-6 via Codex assisted with derivation, literature and issue lookup, writing and checks. Python 3 (standard library). This is a qualitative finiteness result at each fixed complexity. It does not exclude an exceptional finite-order relation or yield an effective cutoff. Differential algebraicity remains open.

## Reproduction record

- 2026-12-29T21:11:32+08:00 · Checked open and closed Physics Commons issues for PC-91001. Same-problem records include [#10808](https://github.com/OpenRSI-Foundation/physics-commons/issues/10808), [#12459](https://github.com/OpenRSI-Foundation/physics-commons/issues/12459), [#8971](https://github.com/OpenRSI-Foundation/physics-commons/issues/8971).
- 2026-12-29T13:12:20.385902+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `dea7949e537d41dd48fec7b44045b23f352a2b875641892945221cf8ffbe02ee`
- Saved output SHA-256 `f639f6f0a626106568732416770ed0bbdea86aa44f6d43bad9b222cce4f70242`
