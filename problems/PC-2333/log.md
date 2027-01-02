# PC-2333 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T12:34:55+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002333/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T12:42:15+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I checked the published strip test and compared the strict and quasi-two-dimensional calculations. I averaged translated cutoffs, isolated the logarithmic annuli, bounded the negative spectral part and controlled smoothing by the repulsive core. I checked the Fourier and overlap normalizations on deterministic grids.

[Qingyun Qian #9964](https://github.com/OpenRSI-Foundation/physics-commons/issues/9964) gave the localization test with unknown pair and valley data. [Tianyu Chen #11704](https://github.com/OpenRSI-Foundation/physics-commons/issues/11704) reports large-spacing analysis and finite-size evidence. Knap et al. discuss logarithmic surface energies. I average wide cuts and control all nonzero Fourier modes of the signed tail from below using the core crowding bound. The exclusion needs no spacing or pair-factor assumption.

## Verification

- 2027-01-02T12:37:10+08:00 · Study file modification time.
- 2027-01-02T12:42:59+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy tests four angular integrals, four discrete convolution spectra and the normalized window overlaps at six widths. The analytic dyadic bound covers all modes.

**Scope.** A ribbon may contain multiple peaks. The result leaves the best isolated morphology, exact in-plane polarization, metastability and coherence of density-constrained phases open. It does not claim zero stiffness for the fixed-density twist experiment.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-002333/) · [Staudinger et al.](https://arxiv.org/pdf/2208.05028) · [Qian #9964](https://github.com/OpenRSI-Foundation/physics-commons/issues/9964) · [Knap et al.](https://arxiv.org/pdf/1112.5662) · [Sánchez-Baena](https://arxiv.org/pdf/2504.02485)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
