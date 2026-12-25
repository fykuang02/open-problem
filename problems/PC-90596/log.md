# PC-90596 research log

Selected work entries with UTC timestamps. The [tool record](trace/events.jsonl) includes web queries with selected links and local command outputs. Early attempts can differ from the final version. Only check.py is needed to reproduce the final diagnostics.

2026-12-23 20:00:21 UTC — Read the force ranges in #5105, #5428 and the new high-friction #5864. Target large drive at fixed arbitrary potential and inertia. In velocity relative to the drive the free Gaussian process has a force-independent covariance. Formal correctors give a current decrement A/F^4 and diffusivity excess 7A/F^4. Need a rigorous remainder, then uniform endpoint optimization for arbitrary weights.

2026-12-23 20:01:50 UTC — For a force-independent lower time threshold try a signed stationary density approximation in the Gaussian frame. Its residual controls all polynomial moments by the mixing estimate. Forward and density-adjoint lifted velocities have first-order term z+U/F; the conditional first-order bias cancels. Integrating the endpoint intercept by parts once gives a centered W/F² term with W'=U.

2026-12-23 20:02:53 UTC — Formal order-one endpoint terms cancel against the signed stationary density, leaving covariance with either endpoint O(F^{-2}). A second integration by parts for the displacement variance keeps its finite-time intercept within O(F^{-4}) of free diffusion uniformly. Exact Fourier checks at A=1/2 and 20/9 passed. The surviving variance slope exceeds the conjectured one by relative coefficient 8A.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090596/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T04:09:53+08:00 to 2026-12-24T04:09:54+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
