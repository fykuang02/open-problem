# PC-4552 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T06:35:30+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004552/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T06:48:24+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

After comparing the isotropic geometry with the cylinder I separated orientational imbalance from a neutral product at the difference wavevector. Bare powers could have exponentially small norms. A smooth cutoff fixed their norms but a direct double commutator still cost m³/N. I retained the initial cutoff and separated the spectra of the two squared amplitudes to recover m²/N. I checked the algebra on all six displaced 3×3 momenta and used the prime factor of L/60 to count distinct levels.

The all-state search found no same-card solution. Wang et al. report different variational behavior on small isotropic systems and a long thin torus, while Huang et al. find incommensurate behavior on cylinders. I combine rotated bond intensities with a number-preserving pair product and a smooth cutoff to give a sector-specific spectral test retaining all three-site terms.

## Verification

- 2027-01-02T06:48:27+08:00 · Study file modification time.
- 2027-01-02T06:50:14+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy checks the identities on a 252-dimensional projected three-particle Hilbert space, enumerates fixed grid momenta and tests the power estimate on cyclic shifts. The small torus has a different filling and is an algebraic control only.

**Scope.** The criterion assumes a symmetry-compatible finite-volume ground vector and a macroscopic height for the normalized pair peak. The gaps at the target couplings have not been determined. No actual ordering momentum or conclusion on locking is claimed.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004552/) · [Wang et al., Eq. (1), Table I and Fig. S3](https://arxiv.org/pdf/2404.11950) · [Huang et al.](https://arxiv.org/abs/2103.04984) · [Agterberg et al.](https://arxiv.org/abs/1904.09687) · [Koma and Tasaki](https://arxiv.org/abs/cond-mat/9708132)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
