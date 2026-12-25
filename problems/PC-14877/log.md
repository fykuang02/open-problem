# Research record for PC-14877

* 2026-12-23 17:51:57 UTC. Read the pinned proof of #5494. A velocity taper cannot follow a general disconnected support. Instead perturb the density by a score and compare one coordinate at a time in Wasserstein distance. Approximate the desired cumulative perturbation by a smooth function of the distribution function itself. On gaps the function must approximate zero in Lebesgue measure.

* 2026-12-23 18:01:22 UTC. Checked the approximation on flat CDF fibers and the dependence on the taper width for power-law edges. Repeated the two-box and dimer calculations. No step identifies the limiting ensemble.

OpenAI Codex (GPT-6) assisted with literature lookup, derivation, writing and checks. The accompanying technical log selects scientific tool inputs, returned URL excerpts and local experiment outputs. It omits private context. Times use UTC. Original prose and data are CC BY 4.0, original code Apache-2.0.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014877/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T02:05:49+08:00 to 2026-12-24T02:05:50+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
