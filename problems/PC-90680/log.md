# Research record for PC-90680

* 2026-12-23 17:46:26 UTC. Read Proposition 9, the problem and the fixed proof of #5561. The fixed-hopping trace drift depends on velocity-weighted transmissions. Track bilinear traces of reflection with diagonal test matrices to close that drift. Higher trace words are needed for quadratic covariations.

* 2026-12-23 17:48:01 UTC. The bilinear reflection equation compares exactly to the product law by a midpoint linearization. Its two generators are killed refresh processes, so the discrepancy decays without any small-anisotropy assumption. Weighted powers of transmission and the two-sided observable X r* then relax to a biased refresh law. The latter observable gives the bracket of the conductance.

* 2026-12-23 18:01:17 UTC. Rechecked the diagonal-noise gauge, the adjoint evolution and the drift of the mixed observable. Repeated the finite Brownian direction checks against the saved output. The result uses the fixed-width diffusion limit and leaves the time-reversal milestone open.

* 2026-12-23 18:05:21 UTC. Correction to the earlier product-law proposal. Substitution in the reflection equation gives the product of two speed covariances, nonzero for the tested three-speed law (matrix drift norm 0.01766250). I replaced that step by a comparison of time translates from the zero state. Their order gives uniform convergence to an unspecified coupling of the channel law with itself and error at most the mean transmission. I rederived the invariant refresh weights from that coupling. The speed factor cancels in the limiting bracket. Repeated the amended script and checked its output.

OpenAI Codex (GPT-6) assisted with literature lookup, derivation, writing and checks. The accompanying technical log selects scientific tool inputs, returned URL excerpts and local experiment outputs. It omits private context. Times use UTC. Original prose and data are CC BY 4.0, original code Apache-2.0.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090680/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T02:05:50+08:00 to 2026-12-24T02:05:50+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
