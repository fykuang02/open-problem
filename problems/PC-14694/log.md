- 2026-12-24T05:53:19.3591526+08:00 Read the card and #2855 PROOF.md. Existing result couples a scattering barrier to oscillator actions at n ≤ t^(1/4). Try an exactly solvable dilation, bounded translation probe and interacting oscillator chain. A bounded speed given by the empirical mean of exp(-J) makes the positive exponential moment factorize for all n/t. Need a stability argument for a lower-bounded Hamiltonian and an explicit distinction between equilibrium and invariant-manifold residence.
- 2026-12-24T05:54:07.0103863+08:00 After reading the Xu et al. and transition-state papers, changed probes to Gaussian position and sine of momentum. Uniform momentum phases kill the cross term, leaving a closed finite-difference overlap through the turnover. Use a smooth lower cutoff in dilation energy. Commuting D-qp through the Gaussian costs h per derivative uniformly in dilation. Exponential bath actions give a uniform speed mark and square-root Poisson concentration can keep errors independent of n.
- 2026-12-24T05:55:44.5057068+08:00 Ran python -I -B -X utf8 check.py. Five direct phase-averaged translation overlaps agreed within 2.4e-15 relative error. The exponential-action tilt gave log growth per unit time 1.541324855 at t/n=1. The geometric number mixture approached the classical mark within 9.5e-6 relative at h=1e-4. Added the logarithmic turnover rate and separated full equilibrium dominance from invariant-manifold dominance.
- 2026-12-24T06:08:58.7560669+08:00 Verified attribution to Bo Chen for #2855, checked the absolute error estimate on arbitrary subsets in the early window and reproduced output.txt on a second run.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014694/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T06:10:51+08:00 to 2026-12-24T06:10:52+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0, threadpoolctl 3.6.0. [Tool excerpts](trace/README.md).
