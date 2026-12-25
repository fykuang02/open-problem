# Research record for PC-9720

* 2026-12-23 17:57:51 UTC. The two regular energy intervals can retain almost all of the unfiltered packet with an exponentially small exceptional probability, by comparing a global polynomial minorant against the free density. Combine that with a deterministic low-rank occupation estimate and the conditional regular-band estimates (2.4) and (2.5) of Yang and Yin. The argument has no quantitative all-energy RMS upper bound.

* 2026-12-23 18:01:24 UTC. Added a reverse comparison by projecting onto the largest spectral bins with phases centered in the window. Compared the exact window covariance with bin sums on a finite box and at orthogonal frequencies. Rechecked that the upper bound for a fixed mass fraction does not imply an all-time RMS upper bound.

OpenAI Codex (GPT-6) assisted with literature lookup, derivation, writing and checks. The accompanying technical log selects scientific tool inputs, returned URL excerpts and local experiment outputs. It omits private context. Times use UTC. Original prose and data are CC BY 4.0, original code Apache-2.0.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009720/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T02:05:50+08:00 to 2026-12-24T02:05:50+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
