# Research record for PC-4550

* 2026-12-23 17:53:39 UTC. Read #4317 and the local REM literature. Chose two ranges of Gaussian Ising interactions, fixed bulk field law, a boundary qubit splitting at mean spacing and weak transverse bulk motion. A first-order conjugation should permit much larger hopping than the level spacing. Computed the neighbor-gap survival function by inserting one marked cluster into the limiting Poisson background.

* 2026-12-23 18:01:19 UTC. Checked the single-flip denominator count, the rank-deficient Gaussian tuples and the typical-level rather than typical-energy sampling convention. Repeated both ranges and the limiting-process CDF simulation. The model uses size-dependent couplings.

OpenAI Codex (GPT-6) assisted with literature lookup, derivation, writing and checks. The accompanying technical log selects scientific tool inputs, returned URL excerpts and local experiment outputs. It omits private context. Times use UTC. Original prose and data are CC BY 4.0, original code Apache-2.0.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004550/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T02:05:49+08:00 to 2026-12-24T02:05:50+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
