# PC-15797 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T14:33:24+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015797/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T14:51:36+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the composition trend and magnetic and quadrupolar signatures with strain splitting in a related pyrochlore. Projected dilute isotropic defect fields to a Poisson kernel. Integrated the magnetic response, minimized the two-channel energy and used radial monotonicity to test finite-temperature onset. Checked the zero-temperature identities and the low-temperature powers by quadrature.

No same-problem solution was found. Wakita et al. report asymmetric suppression and a peak near x=0.01. Martin et al. study random strains in a related Pr pyrochlore. I solve the competing-mode ground-state minimization in a specified strain closure and derive distinct endpoint tests using a static splitting distribution.

## Verification

- 2027-01-02T14:36:43+08:00 · Study file modification time.
- 2027-01-02T14:53:56+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy quadrature checks both derivatives of the averaged doublet energy, a mixed minimum and the two small-temperature coefficients. It does not use fitted experimental parameters.

**Scope.** The two-mode Weiss closure and projected isotropic defect distribution are assumptions. The disordered ensemble does not identify a spin liquid. The actual couplings, strain law and ground state of the material remain unresolved.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015797/) · [Wakita et al.](https://arxiv.org/pdf/1509.04583) · [Takatsu et al.](https://arxiv.org/abs/1506.04545) · [Kadowaki et al.](https://arxiv.org/pdf/1809.00311) · [Nii et al.](https://arxiv.org/abs/2109.11876) · [Martin et al.](https://arxiv.org/abs/1708.01845)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
