- 2026-12-24T05:53:15.2872041+08:00 Read #4767's thermal stream proof and the listing of #336. The weighted Fourier criterion of #4767 can fail in one dimension for a low-temperature Ising model in a nonzero field. Try all translates of a block heat bath with boundary pinching. A single block does not contract a boundary observable. Couple the conditional marginal on the active sites and charge for adding one or both outside spins only when needed. Use a site-dependent weight within the sweep to average bad placements.

- 2026-12-24T05:54:30.1575052+08:00 Read the original quadratic material, #4767 §§3–6 and card sources. Checked the recent Gibbs sampler papers including arXiv:2610.03578 for overlap with a Floquet problem. Replaced the Fourier seminorm with a decomposition into whole supported operators. A middle-third hit gives a loss even when another active site is at the edge. At three or more sites simply count input and output. Ran python -I -B -X utf8 check.py. Exact Fourier test at log 2 gives 666/365. The conservative certified block length is 4362, and net loss is at least 11p/150.

- 2026-12-24T06:08:20.4734081+08:00 Made the smallness requirement on p during the reverse sweep explicit after cross-review. Rechecked that the factor 3 multiplying the isolated generator weight arises from a nearest-neighbor free rotation, even when the block has more than one physical spin per cell.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005158/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T06:10:56+08:00 to 2026-12-24T06:10:56+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0, threadpoolctl 3.6.0. [Tool excerpts](trace/README.md).
