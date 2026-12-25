# PC-13389 · Research record, 23 December 2026 UTC

* 2026-12-23 10:11:45 UTC. Checked the scope of accepted #4805, fetched the proof and reviewed the exact finite-q target.
* 2026-12-23 10:15:15 UTC. The four-layer Choi matrix is a sandwich of two outer reshuffles and two parallel inner reshuffles. Average away one outer Gram on each side. Entropy convexity gives a strictly positive gain at every q. Large-q moments should count diamonds of noncrossing partitions.
* 2026-12-23 10:16:55 UTC. Matched the four-gate network to a diamond of permutations. Three Weingarten moment checks, including q=2, give strictly larger deficits after each outer reshuffle. The exact rational program yields rate <= 0.775648 at q=2 and large-q deficit >=119/384.

[Tool events](trace/events.jsonl) record selected web lookups, source edits and local verification with UTC times. Commands are relative to this directory. Personal paths were removed. Research notes are marked log. The trace is a selection and does not cover every action.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013389/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T18:48:41+08:00 to 2026-12-23T18:48:42+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0. [Tool excerpts](trace/README.md).
