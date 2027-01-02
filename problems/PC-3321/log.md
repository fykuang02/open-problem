# PC-3321 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T10:35:00+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003321/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T10:44:22+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the Nb-Re interpretation to the constant-singlet impurity equations and isolated the zero-mean obstruction. Used an anisotropic scattering direction to derive a rank-one determinant relation. Added the rotated pair to remove the alignment singularity and tested the conditioning bound.

No matching prior issue appeared in the all-state search. Frigeri et al. and Samokhin provide forward impurity equations, and Haran and Nagi study anisotropic scattering. I give an inverse construction for two zero-mean shapes, an error bound and the resulting interaction test motivated by the symmetry-resolved Nb-Re work of Strohmeier et al.

## Verification

- 2027-01-02T10:44:40+08:00 · Study file modification time.
- 2027-01-02T10:46:49+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy verifies positivity, collision projection and inversion of 1024 synthetic eigensystems including aligned probes. A separate matrix inversion reproduces the physical gap amplitude and interaction ratios.

**Scope.** A two-channel weak-coupling result. The numerical data are synthetic. Microscopic realization of the four scattering ensembles, actual material overlaps and cutoffs, additional harmonics and the origin of any effective mixed coupling remain open.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003321/) · [Smidman et al.](https://arxiv.org/abs/1609.05953) · [Strohmeier et al.](https://arxiv.org/abs/2606.04742) · [Samokhin](https://arxiv.org/pdf/1002.4639) · [Frigeri et al.](https://arxiv.org/pdf/cond-mat/0505108) · [Haran and Nagi](https://arxiv.org/abs/cond-mat/9612031)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
