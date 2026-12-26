# PC-1295 research log

2026-12-27. Read the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001295/) and [Lan and Lobo](https://arxiv.org/pdf/1404.3220#page=6). Compared the setting to [contact spectral theory](https://arxiv.org/abs/1805.07229) and the [moving polaron](https://arxiv.org/abs/2606.21567). No same-problem submission found in the batch search.

The concern was loss of a strict Rayleigh improvement when passing to a continuum infimum. I used finite active Schmidt rank inside the infinite-rank pair kernel, then inactive-degree induction to rule out cancellation. The radial projection check separates pure s-wave scattering from a separable zero-range model. For the curvature I kept the positive binding shift in the resolvent until after differentiation and integrated the small-transfer annulus explicitly.

[Checks](check_output.txt) cover the active commutator, a rank defect, the Schur denominator and the weak-coupling coefficient. No infinite-cutoff mass identification is claimed.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
