# PC-3894 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T03:36:18+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003894/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T03:46:28+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I examined the total-fluctuation definition, binned the local overlap, and tested a spectral difference estimator against a uniform finite-volume offset. Completing the square on the four edges incident to zero exposed the correction. I separated the norm assumptions for convergence and the one-sided bound. I then compared ring subtraction with optimizing over an unknown common offset, which gives a finite lower witness by compactness. I tested both variants on a signed covariance.

The global susceptibility measures the zero mode. Nonzero modes alone recover a spatial range under explicit tail hypotheses, while keeping both thermal and reference fluctuations and allowing signed correlations.

## Verification

- 2027-01-02T03:49:17+08:00 · Study file modification time.
- 2027-01-02T03:50:11+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy checks the exact energy decomposition and range bounds on a signed covariance, a uniform offset and periodized Gaussians of four widths. It tests the annulus and the strict witness at four radii under three offsets.

**Scope.** The actual low-temperature behavior remains open. The analysis requires spatial data or bounds along the peak line, and the squared-covariance range need not track a tail of vanishing weight.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003894/) · [Guiselin, Berthier and Tarjus](https://arxiv.org/pdf/2105.08946) · [Later equilibrium study](https://arxiv.org/abs/2507.03590)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
