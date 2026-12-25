# PC-90587 research log

2026-12-23 (UTC+08:00). Selected research activity and checks.

19:42  Compare the hot-shell bounds of #4993 and #5410 and identify the scale at which the deterministic dissipation coefficient enters.
19:44:49  Use the normal form from #4993 and the local transition bound of #5410. Side occupation measures on the fast time scale see two isolated Gibbs pairs. Compute the exact friction and quadratic variation.
19:45:44  For fluctuations include the order -8 mean drift and the side Poisson correction. Use momentum parity of the Hamiltonian transformations and the zero average of a times its angular primitive. Checked the Malliavin estimate against Hairer, Lemma 4.11 and Theorem 4.8.
19:47:28  Checked the factor 128 and the mean-square cosine coefficient by integration by parts. The stopping argument requires fixed d>0, so no assertion about descent all the way into a bounded set was made.
20:06:48  Further test the cooling approximation until the central momentum falls to P^(3/4). The integrated inverse-square drift errors are still negligible on the passage fluctuation scale, giving a sharper equilibrium remainder.
20:07:34  Extension holds for 1/2 < alpha < 7/8. The two strict endpoints control the generator error and the terminal eighth power respectively. Checked the limiting passage variance by numerical quadrature.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090587/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:07:54+08:00 to 2026-12-23T20:07:54+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
