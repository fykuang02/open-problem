# PC-12054 work log

24 December 2026, UTC. [Problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-012054/). The page and prior-issue query was recorded at 10:42:18 by the local lookup script. No matching submission appeared in the index or issue search. Read the weak-deformation construction and the free-fermion discussion. The half-hierarchy result motivates testing the two independent harmonics of the full hierarchy.

The product constraint in the symbol ring leaves independent first and second elementary coefficients for three or more particles. The two-particle case loses the second coefficient. Dividing by the first difference leaves a symmetric two-variable residue. The oriented bilocal kernel must be antisymmetrized before taking the forward value.

At 10:53:34 UTC three symbolic tests settled the sign of the residue. The first check script treated a constant as an ordinary Python integer and failed at 10:53:53. Using a SymPy Integer instead fixed the zero mode. At 10:53:58 the harmonic tests and six bilocal examples passed. The proof uses no finite harmonic cutoff.

The first manuscript write was at 10:55:01. Run `python -I -B -X utf8 check.py` and compare the result with [output.txt](output.txt). This is an expert-review problem with a local consistency test.

[Research excerpts](trace/original.jsonl) include timestamped search or page results, exploratory computations, file-write excerpts and local checks. They are selective. The outputs for web calls retain returned arXiv links. Exploratory commands may include rejected trials. File-write excerpts show the beginning of a write. Intermediate handwritten calculations were not independently recorded. Local paths and unrelated metadata are omitted.

## Independent check

At 2026-12-24T18:42:18+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-012054/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T19:00:43+08:00 to 2026-12-24T19:00:44+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
