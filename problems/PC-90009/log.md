# PC-90009 development notes

OpenAI Codex (GPT-6) assisted with research, formal calculations and checking. The following selected milestones were recorded during the work. All times are UTC. See [trace/events.jsonl](trace/events.jsonl) for selected source lookup requests and local commands. The numerical checks are supplementary.

- 2026-12-23 19:52:11 UTC — Checked the accepted three-mode construction #1619 and the unrestricted solution #652. For the former, exactly eliminate the fast mode before bounding the resolvent. At frequencies of order 1/t the two opposite off-diagonals of the second pencil can be balanced by a t² spatial weight when M is of order t^(-5). The resonance has multiplicity L-1, so the coefficient should depend on a path adjacency spectrum.

- 2026-12-23 19:53:29 UTC — The exact matrix polynomial check and companion roots at four lengths, four t values and two onsite constants agree with a cos(pi/L) shift. Use normality of the first-order resonant path matrix to keep the lower bound uniform in L, with the last coordinate handled by a Schur complement.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090009/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T04:09:51+08:00 to 2026-12-24T04:09:51+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
