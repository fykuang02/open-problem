# PC-851 development notes

OpenAI Codex (GPT-6) assisted with research, formal calculations and checking. The following selected milestones were recorded during the work. All times are UTC. See [trace/events.jsonl](trace/events.jsonl) for selected source lookup requests and local commands. The finite rational bounds in check.py are part of the proof.

- 2026-12-23 20:02:43 UTC — Compared #315 with the test-function determinant from damped #654. Replacing the Gaussian by a compact cosine law per full Brownian-bridge eigenvalue lowers the variance coefficient to (pi²/4−2)/3. For arrival use a short list of selected heavy beads, interlacing their displacement energy and velocity caps, with skipped sections controlled by suffix order.

- 2026-12-23 20:04:10 UTC — Fourteen mass ranges suffice. With K=0.02642, each certified early impulse is below 0.001. Initial coarse pi upper bounds failed the variance ceiling 0.156, so used 355/113. The smallest downward-rounded geometric margin is 84/1000. The extra damping terms of #654 are absent here.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-000851/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T04:09:51+08:00 to 2026-12-24T04:09:51+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
