# PC-12609 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T10:35:01+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012609/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T10:44:22+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read the symmetry and harmonic tables and separated the two diagonal orientations in the orbital-odd pair channel. Evaluated the quasi-one-dimensional doublet first, then kept the planar orbital with spin-orbit coupling. Compared polarized and unweighted contours and varied hybridization at fixed interaction.

No earlier same-problem submission was located. Yuan, Berg and Kivelson give the orbital construction and a multichannel degeneracy. Wang, Wang and Kallin study extended repulsion. I isolate the one-strength diagonal interaction on their symmetry background, quantify the polarization effect using the Yuan et al. dispersion, and bound how small an extra kernel cannot close the scale gap.

## Verification

- 2027-01-02T10:42:06+08:00 · Study file modification time.
- 2027-01-02T10:46:49+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy contour integration compares grid refinements, evaluates determinant residuals and checks the cofactor polarization by direct diagonalization. The program also varies hybridization and tests the operator-norm threshold.

**Scope.** Leading-log intraband model and numerical Fermi-surface quadrature with specified planar hopping choices. The crossover scan holds chemical potentials fixed. The material interaction, other channels and the phase below the transitions are unresolved.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012609/) · [Yuan, Berg and Kivelson on strain](https://arxiv.org/abs/2106.00935) · [Their multiband calculation](https://arxiv.org/pdf/2209.14310) · [Wang, Wang and Kallin](https://arxiv.org/abs/2207.11180)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
