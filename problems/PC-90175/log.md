# PC-90175 · research log, 24 December 2026, UTC+8

05:54–05:58. Checked the statement and both accepted proofs #2246 and #2329. Both establish the line estimate. Target two buffers on finite rings and an entropy expansion for the full periodic law. Merely estimating the finite law on one local window would leave the full ring entropy undetermined. A continuity bound on both long words would also introduce the volume.

05:58. Use the contracting random maps of #2246. Put excess sites in initial gaps, leaving the coupled cores exactly unchanged. Need a periodic search fallback for fewer than two surviving neighbors. Use two simultaneous swaps, then grow the observed parts of both flanks from both ends. The larger the chain-rule indices, the wider both conditioned buffers. For entropy, compare four quarter arcs after a short macroscopic time from a deterministic state.

05:59–06:00. Fixed an unhashable test-set input to the entropy cache. The noisy XOR two-buffer CMIs for 8, 12 and 16 sites were about 0.04036, 0.01511 and 0.00737. The two-ended chain rules agree with the four-entropy expression. I checked that grouped readout coins in the isolated holes are moved intact together with the uniform hidden word.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090175/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T06:10:52+08:00 to 2026-12-24T06:10:53+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0, threadpoolctl 3.6.0. [Tool excerpts](trace/README.md).
