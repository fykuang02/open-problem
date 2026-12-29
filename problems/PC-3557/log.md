# PC-3557 research log

AI-assisted work summary, with selected checks and timestamps. This is not a session transcript.

2026-12-30T00:47:11+08:00 · Queried all issue states for PC-3557 and checked the problem against the accepted collection. [Challenge #11350](https://github.com/OpenRSI-Foundation/physics-commons/issues/11350) questions a source attribution. The exponent comparison here uses Eq. (26) of the 2023 paper. No prior solution to PC-3557 was found.

2026-12-30 00:51 +08:00 · Compared the energy and speed scaling in the 2023 source. A regular simplex alone loses all curvatures at once. Added transverse pairs to retain one soft mode and an inactive contact to trap the outgoing path. Checked that only one parameter must be tuned in the Poisson measure.

2026-12-30T01:01:51+08:00 · Verified the argument against the sources below and ran `python -B -X utf8 check.py`. Exact rational checks cover the saddle curvature, nonzero cubic and transverse stiffness for dimensions 2 through 25. Passage-time and probability estimates are proved analytically. The complete numerical output is in [check_output.txt](check_output.txt).

[Jamming, relaxation, and memory in a structureless glass former](https://arxiv.org/abs/2304.11100), Eq. (26) and Fig. 2, provide the comparison. I use the overdamped Poisson tracer with harmonic overlaps and a uniform starting point independent of the field.

Limitation. The lower bound is for the disorder average at fixed dimension, with unconditioned random initial position and Poisson obstacles. It remains valid after conditioning on eventual positive-energy strict minima. Constants can vanish rapidly with dimension. It does not derive the infinite-dimensional DMFT exponent, establish dominance of these cages or apply directly to interacting Mari–Kurchan particles.

## Reproduction record

- 2026-12-30T00:58:12+08:00 · Checked open and closed Physics Commons issues for PC-3557. Same-problem records include [#11350](https://github.com/OpenRSI-Foundation/physics-commons/issues/11350).
- 2026-12-29T17:00:48.814251+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `06d33ea2bb06ac93fb1b6754bfeff1637a40a92dd48ed597538b0a03abb982ec`
- Saved output SHA-256 `77bea9c5a1a8dd8672ff3d30bc7134e01f66991c762c79b7e8ac1572f9f78194`
