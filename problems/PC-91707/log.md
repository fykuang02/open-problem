# PC-91707 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T00:23:53+08:00 · Read the catalogue and checked the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17967) with an all-state GitHub issue search. The catalogue had no previously accepted answer for this question.
- 2027-01-02T00:44:37+08:00 · Searched both number formats again and checked recent issue titles. No additional same-problem submission appeared in this check.

## Work and comparison

Checked both layers by backwards averaging. The Gaussian prediction alone does not control a binary entropy difference. Used noisy logarithmic bins to get a one-sided data processing bound, compared their vector by conditional layer replacement, and evaluated the resulting covariance spectrum. Verified the triangular sum on the exact six-bit distribution and the coefficient by quadrature.

Wang, Liang and Yang predict 1/32 for the pointwise tail from Gaussian hydrodynamics. A smoothed multiscale comparison controls a growing vector of observables of the binary chain and gives a rigorous one-sided bound at that coefficient.

## Verification

- 2027-01-02T00:34:52+08:00 · Study file modification time.
- 2027-01-02T00:45:42+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Two-layer backwards averaging and innovations through 41 steps, exact six-bit record, numerical integral.

**Scope.** This does not give a matching upper bound or prove that the pointwise limit exists.

## Sources

[Xiaotian Li, proposal #17967](https://github.com/OpenRSI-Foundation/physics-commons/issues/17967) · [Wang, Liang and Yang, Eq. (9)](https://arxiv.org/pdf/2610.36058#page=5) · [Iadecola, Sec. III](https://arxiv.org/pdf/2607.06689v2#page=6)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
