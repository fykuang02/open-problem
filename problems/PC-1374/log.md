# PC-1374 work log

24 December 2026, UTC. [Problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-001374/). The page and prior-issue query was recorded at 10:41:17 by the local lookup script. The catalogue query found two issue-number matches on unrelated topics. The contribution index had no same-problem entry.

Looked up stabilizer parent constructions and volume-law examples. The test here requires all local sums, so checking connectivity just for a convenient Hamiltonian would be insufficient.

Distinguish a pair label from a physical site. Short labels lifting twice are supported on mirrored cliques. A spanning-tree choice of orientation suffices even if other edges disagree. On 2026-12-24 at 10:49:34 UTC a transpose-permutation test gave the predicted components. At 10:49:56 the direct Pauli-orbit test agreed for 63 separated permutations in total. These checks led to the component-size transition example.

The first manuscript write was at 10:50:38. Run `python -I -B -X utf8 check.py` and compare the result with [output.txt](output.txt). This is an expert-review problem with a local consistency test.

[Research excerpts](trace/original.jsonl) include timestamped search or page results, exploratory computations, file-write excerpts and local checks. They are selective. The outputs for web calls retain returned arXiv links. Exploratory commands may include rejected trials. File-write excerpts show the beginning of a write. Intermediate handwritten calculations were not independently recorded. Local paths and unrelated metadata are omitted.

## Independent check

At 2026-12-24T18:41:17+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-001374/), contribution index and GitHub searches were checked. The search returned 2 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T19:00:44+08:00 to 2026-12-24T19:00:44+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
