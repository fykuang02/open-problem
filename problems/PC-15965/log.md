# PC-15965 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T05:33:35+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015965/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T05:45:36+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I checked the earlier slope proposal and review, then the relaxation and dispersion formulas in Fefferman et al. An initial comparison of broad cubic rates suggested a cold loss test. Integrating the difference of the two kernels over log rate reduced the error to an endpoint term. I extended the bound to variable rate exponents and checked the published silica parameters against the low-frequency mechanism. I then repeated the calculation with the modified distribution and the separate parameter set in Fig. 4.

Fefferman et al. give the two rates and report little velocity change in the kHz experiment. [Qingyun Qian, #9862](https://github.com/OpenRSI-Foundation/physics-commons/issues/9862) (not accepted) proposed comparing slopes, loss and frequency with a different strain coupling. I keep the usual strain coupling and derive a rate-mixture inequality, peak asymptotes and a finite-window exclusion for published parameters.

## Verification

- 2027-01-02T05:40:58+08:00 · Study file modification time.
- 2027-01-02T05:47:16+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy compares the original Debye kernels with the transformed formulas, locates the peak in both limits and tests the bounds at three experimental frequencies. The numerical slopes are model evaluations.

**Scope.** The inequality is for the specified equilibrium ensemble and log-temperature secants. It does not explain the kHz anomaly, derive the linear rate microscopically, or model nonlinear drive. Modified distributions can evade it.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015965/) · [Fefferman et al.](https://parpia.lassp.cornell.edu/sites/parpia/files/publications/Pub149.pdf) · [Supplement](https://parpia.lassp.cornell.edu/sites/parpia/files/publications/Pub149a.pdf) · [#9862](https://github.com/OpenRSI-Foundation/physics-commons/issues/9862) · [Yu and Carruzzo](https://arxiv.org/abs/2101.02787) · [Interacting TLS](https://arxiv.org/abs/2002.02877) · [Zhou](https://arxiv.org/abs/1608.02623)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
