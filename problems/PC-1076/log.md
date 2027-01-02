# PC-1076 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T08:34:49+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001076/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T08:50:04+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the one-body mass-gap model to the full recoil terms. Dividing by the reduced kinetic prefactor gave a common pole subtraction and an affine mass interpolation. I integrated the phase error across the edge and estimated static excitation weight by a projection above the sea. I tested the exchange contraction on symmetric momenta and the trace coefficient in logarithmic variables.

The GitHub number match concerned an unrelated issue. I use the mass-gap Slater trial of Chen, Dizer, Ramos Rodríguez and Schmidt, add an affine lower comparison for arbitrary states, and adapt the determinant trace method of Gebert, Küttler, Müller and Otte to a low-excitation spectral projection. The resulting residue bound does not assume that the mobile state is a determinant.

## Verification

- 2027-01-02T08:39:32+08:00 · Study file modification time.
- 2027-01-02T08:50:15+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy checks the three-dimensional Slater reduction, the lower comparison and overlap estimate in a small collinear basis, and convergence of the logarithmic trace coefficients.

**Scope.** No crossing or nonzero slope jump is proved. The estimates give upper orders only, require bounded crossing locations and assume the specified common form core and finite thermodynamic shifts. No equivalence with every zero-range regulator is asserted.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-001076/) · [Lan and Lobo](https://arxiv.org/abs/1404.3220) · [Peng et al.](https://arxiv.org/abs/2102.13344) · [Chen et al.](https://arxiv.org/pdf/2507.15957) · [Massignan et al.](https://arxiv.org/abs/2501.09618) · [Moser and Seiringer](https://arxiv.org/pdf/1807.00739) · [Gebert et al.](https://arxiv.org/abs/1407.2512)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
