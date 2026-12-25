# PC-90018 development notes

OpenAI Codex (GPT-6) assisted with research, formal calculations and checking. The following selected milestones were recorded during the work. All times are UTC. See [trace/events.jsonl](trace/events.jsonl) for selected source lookup requests and local commands. The finite rational bounds in check.py are part of the proof.

- 2026-12-23 20:06:16 UTC — Read the #1386 seed and recursion proof. Test retaining the same state space but pricing portions of previously dropped long pairs using a triangle inequality on adjacent walls.

- 2026-12-23 20:07:11 UTC — Exploratory floating point transfers at d=80,120,160,200 and d=84 followed by a scale search suggested K=1.35 and N around 77,300. At K=1.34 the tested plans failed. Only certify the former and use exact bounds at every step.

- 2026-12-23 20:09:07 UTC — Certified seed ceiling 27,691,282 in trillionths at 77,400 sites and a uniform tail ratio below 0.418. A control replacing the corrected transfer by the earlier one gave 44,208,713 in trillionths at the same settings. The two-run charge passed exact checks on all binary words of length at most 12 for six cutoffs.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090018/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T04:09:51+08:00 to 2026-12-24T04:09:52+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
