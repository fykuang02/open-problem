# PC-13612 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T08:34:51+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013612/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T08:50:04+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the paper's normalization, reported slope and stationary curves with its high-temperature collision model. I retained the two forward spin paths, reduced the Maxwell kernel to radial integrals and tested the half-height signs with continuous-cell residuals. I read the closest warm-gas point to resonance and adjacent curve vertices from the source figure.

The GitHub search returned no same-card issue. [Etrych, Morris, Fischer et al.](https://arxiv.org/pdf/2508.06493v2) give the stationary FDA curves, mean-field coherence factors and scalar thermal amplitude. I retain velocity and spin exchange in the RF propagator, prove the sign of the resulting width correction and estimate it with a continuous residual bound.

## Verification

- 2027-01-02T08:45:10+08:00 · Study file modification time.
- 2027-01-02T08:50:19+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Python 3 with NumPy brackets half-widths at seven exchange weights using a weighted residual including the unbounded velocity tail. It reproduces the approximate figure reading. Ordinary double precision is used.

**Scope.** The closure assumes uncorrelated Maxwell encounters, a free reference branch and a prescribed exchange weight. No controlled reduction at finite fugacity, full finite-detuning curve, explanation of the weak-slope anomaly or calculation of the near-critical repulsive shift is claimed.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013612/) · [Etrych et al., Figs. 2–3 and Appendices C–D](https://arxiv.org/pdf/2508.06493v2)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
