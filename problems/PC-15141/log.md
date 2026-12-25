- 2026-12-24T06:00:37.3259941+08:00 Read #4284 and #5052 original materials and #2953. Checked arXiv:2110.01671 and 2404.11360 for the card context. Fixed-width weak diagonal ETH in a regular spin model is already known and #5052 defeats a universal claim in shrinking shells. Target a quantitative obstruction for broad shells. Use the contrast from #5052 but count whole shifted copies of the spectator spectrum. Two groups from distinct core energies or parity sectors should persist at every width bounded below, even on a grid with gaps of order 1/M.

- 2026-12-24T06:01:20.4776213+08:00 Strengthened the plan to exponential width resolution with random jitter confined to a fraction of one grid spacing. Beyond frequencies proportional to M, the jitter gives a fixed characteristic-function deficit. A net and a product Markov estimate permit exponentially many test frequencies. At small frequencies use the centered Gaussian expansion and a signed sinc minorant. python -I -B -X utf8 check.py counted exact rational levels in three shifted windows. At M=112 the tilt-corrected ratios were 1, 1.003656 and 1.003699. Corrected scope of this check to mesoscopic counting only. The exponential-resolution proof needs continuous jitter.

- 2026-12-24T06:08:14.8914149+08:00 Checked the pinned problem page title and the proof's grid endpoints. Specified that the stage is taken large enough in M for core slots to be nonadjacent, preserving the claimed gap lower bound. The stationary contrast is on two entire core spaces, so a split cluster can be counted by its average in any eigenbasis.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015141/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T06:10:55+08:00 to 2026-12-24T06:10:57+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0, threadpoolctl 3.6.0. [Tool excerpts](trace/README.md).
