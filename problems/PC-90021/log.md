# PC-90021 development notes

OpenAI Codex (GPT-6) assisted with research, formal calculations and checking. The following selected milestones were recorded during the work. All times are UTC. See [trace/events.jsonl](trace/events.jsonl) for selected source lookup requests and local commands. The finite rational bounds in check.py are part of the proof.

- 2026-12-23 19:55:21 UTC — Read #654 (continuous existence and optimum bounds), its review #2033 and #723. Prefix moments of t v-u directly bound the weighted force integrals, suggesting a t^(-2) bound on shifted energy. To differentiate switches, control creation of new contact on the negative side by total variation on thin strips, rather than assuming finitely many crossing times.

- 2026-12-23 19:56:44 UTC — An integer comparison at the two endpoint radii and 100 energy fractions bounds the entire tail below 0.0287 at 11000, below 0.016 at 19000. The latter allows a second route using only #723's earlier elementary force floor. On the positive-overlap side a reference-only strip bound controls the force variation even at accumulation points.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090021/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T04:09:51+08:00 to 2026-12-24T04:09:51+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
