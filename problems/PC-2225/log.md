# PC-2225 research log, 24 December 2026 (UTC+08)

Compared #271 and #4716, the ring extensions discussed in #1512, and Hara–Koike's ballistic equilibration theorem for free particles. The conserved total-number split of #271 suggests testing whether even fixing both species counts can leave a hidden macroscopic split.

Use the open infinite-repulsion chain with conserved ordered colors. The spin of a spatial prefix differs from that of a fixed word prefix by at most the fluctuation in its particle count. To keep the whole microcanonical marginal on every short interval, repeat a coherent uniform seed of length equal to the window and use its sign reversal on the other half. This keeps both counts sharp. A contiguous initial Fermi sea in position space gives nonequilibrium preparation and an open sine transform with small dephased covariance error. Test that the local spin coherences really disappear under the word trace and that open-chain gaps have bounded multiplicity.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002225/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T04:09:52+08:00 to 2026-12-24T04:09:52+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
