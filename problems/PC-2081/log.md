# PC-2081 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T04:35:46+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002081/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T04:49:26+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I checked the spatial test in Theorem 1.5 and distinguished the fixed-disorder question from weak-coupling transport. I separated the common source shift by block elimination. A direct resolvent norm bound diverged with the height, so I used site averaging on a dissipative exterior and checked the log-determinant derivative. I separated the single-source resonance from the off-resonance regime.

I use the fixed-source test convention of Fu, Theorem 1.5, with disorder strength now held fixed. A common Gaussian shift and a tail bound for a cavity determinant give a quantitative obstruction even when several sources are tested together. The obstruction is compatible with weak-coupling limits and with random spectral weights in other transport models.

## Verification

- 2027-01-02T04:42:03+08:00 · Study file modification time.
- 2027-01-02T04:50:57+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy tests 108 source shifts and 48 cavity identities on a three-dimensional torus. It checks the cancellation under single-source normalization at three broadenings.

**Scope.** The problem leaves the averaging convention open. The disorder expectation, a random prefactor, normalization by the local spectral density, and macroscopic source averaging may still permit diffusion. No claim about the shape in these variants is made.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-002081/) · [Black, Drogin and Hernández](https://arxiv.org/abs/2506.06468) · [Fu, Theorem 1.5](https://arxiv.org/pdf/2611.00598#page=8) · [Gao, uniform disorder](https://arxiv.org/abs/2612.44282)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
