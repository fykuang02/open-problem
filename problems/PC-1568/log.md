# PC-1568 research log

2026-12-23 (UTC+08:00). Selected research activity and checks.

20:26  Check the transient spectral-statistics question in a random periodic homoclinic ensemble.
20:34:21  The extreme off-diagonal Laurent coefficients of a based periodic Ablowitz–Ladik monodromy recover both boundary values. Its full coefficient vector therefore closes under the Lax equation, allowing direct ensemble moment evolution. Also test whether homogeneous statistics must settle down.
20:36:46  Verified the four extreme Laurent readouts and the differentiated transfer product on fixed arrays. The discrete conserved Hamiltonian controls the uniform grid bound. The periodic recurrence example precludes requiring convergence to a stationary law.
20:43:33  Added an explicit uniform O(h^(1/4)) grid error through any bounded time horizon by input Fourier smoothing, grid L2 stability and a one-dimensional sup estimate.
20:44:36  A symbolic test of the recurrent scalar ansatz gives zero compatibility residual. The domain in this paper remains periodic, and no density is postulated at atoms.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001568/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:48:25+08:00 to 2026-12-23T20:48:25+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).


## Local revision after the December 24 review (UTC+8)

I separated generic polynomial evolution from the static spectral inverse, corrected the energy growth estimate and expanded both analytic proofs. I tested a uniform single-phase cosine ensemble by exact integer convolution and a residual estimate, then independently compared a continuum split-step calculation. Details and the scope of the new checks are in [revision.md](revision.md). The initial trace excerpts describe v1.
