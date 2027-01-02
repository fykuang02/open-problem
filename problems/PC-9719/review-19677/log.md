# PC-9719 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T03:36:16+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009719/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T03:46:28+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I checked the half-mass convention and both parts of the cited theorem. A bound from the expected exceptional fraction alone does not sum over torus sizes. I paired interior square states with full eigenstates, then used a one-direction recurrence to compensate for the pairing error at the exact half-mass threshold.

I use the median formulation discussed in #3226. Yang and Yin already imply the requested disorder median by expected exceptional counts. The additional conclusion here is summable sample-size concentration. Independent squares, isolated-level pairing and a discrete mass gain preserve the precise one-half threshold under vector errors.

## Verification

- 2027-01-02T03:43:51+08:00 · Study file modification time.
- 2027-01-02T03:50:11+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy checks 150 outward amplitude paths and 75 residual-to-eigenvector estimates on a periodic square. These check deterministic steps only.

**Scope.** The proof uses the recent preprint without independent verification. It requires a larger minimum torus size, allows constant slack in the radii and does not identify leading constants or control every eigenstate.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-009719/) · [Yang and Yin, Theorem 1](https://hexagonmath.org/pdf/2612.01988v1#page=4) · [Combes, Germinet and Klein](https://arxiv.org/abs/0804.3202) · [Median formulation](https://github.com/OpenRSI-Foundation/physics-commons/issues/3226)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.

## Review follow-up · 2027-01-02

[Review by Xiao Huang, #19677](https://github.com/OpenRSI-Foundation/physics-commons/issues/19677). I distinguished matrix size m from spatial dimension two and made the bulk-energy bound explicit in the propagation estimate for the mass increment.

Prepared with GPT-6 via Codex. The original fixed version remains accessible. This note records a revision and does not replace the original research history.
