# PC-9181 research record

* 2026-12-23 17:27:40 UTC. Napp et al. derive a log-squared Schmidt profile in a toy model. I will address the lower side of the truncation tail in the actual random circuit. A box containing nested paths can produce a maximally entangled endpoint minor. Conditioning first on exterior output protects independence of the internal Haar gates. A negative moment of the determinant, scaled by its dimension, should keep the price proportional to the box area.
* 2026-12-23 17:28:53 UTC. A separate argument targets actual sampling TV. On a patch close to a graph-state circuit the next column has many uniform matched symbols after conditioning on the prefix. The classical affinity of such a law with any rank-D Born measurement is at most sqrt(D/alphabet size). Disjoint patches give a growing typical lower bound even with fixed tolerance under the deterministic compression in Napp et al. Algorithm 1.
* 2026-12-23 17:30:25 UTC. Exact path contraction tests through four edges and dimensions 2–4 agree with the permutation law. The affinity bound is saturated by uniform matched subsets. The local determinant argument yields only a small tail at a specified cut, while rare well-aligned patches give a fixed-TV sampling consequence below polynomial scale.

[Selected tool events](trace/events.jsonl) give UTC timestamps, public searches or lookups, edits and offline check output. Entries are excerpts with local directory names removed. Research notes are separate from tool events.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009181/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T01:35:22+08:00 to 2026-12-24T01:35:23+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
