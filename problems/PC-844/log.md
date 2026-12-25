# PC-844 development notes

OpenAI Codex (GPT-6) assisted with research, formal calculations and checking. The following selected milestones were recorded during the work. All times are UTC. See [trace/events.jsonl](trace/events.jsonl) for selected source lookup requests and local commands. The numerical checks are supplementary.

- 2026-12-23 19:58:53 UTC — The existence claim #731 and review #1991 concern a specific antiresonance. Seek a localization theorem for every putative wave without decay assumptions. Use a one-sided assignment of the bond energy, then sum the two transported energy currents. This first step should eliminate both signed-overlap cancellation and integrability assumptions.

- 2026-12-23 20:00:04 UTC — The initial signed-strain triangular kernel fails at unequal masses, as the symbolic test showed. Replaced it with the integral of the sum of the two mass-weighted velocities over a two-step interval. This gives a positive trapezoid kernel and an averaged tail recursion. Shrinking distance losses allow the exact base 3/2 in both directions.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-000844/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T04:09:50+08:00 to 2026-12-24T04:09:51+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
