# PC-3655 work log

24 December 2026, UTC. [Problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-003655/). The page and prior-issue query was recorded at 11:03:14 by the local lookup script. No matching submissions appeared in the contribution index or GitHub search. The literature check covered space-time duality, unitary boundaries and finite-field Clifford masking. The explored gate adds a cubic phase to a linear permutation. The initial Laurent-matrix test at 11:06:47 gave trace 4+z+1/z, determinant one and small-ring linear periods 6, 6 and 30 for lengths 2, 4 and 6.

For a Weyl shift, taking a finite difference of the accumulated phase reduces its degree to two. The script compares quadratic sums and brute force. Some first tests paired a returning shift with nonmatching phase labels, giving a vanishing correlation. At 11:07:17 the shift-only probe gave a clean length-six revival at 30 periods, retained in the revised examples.

The proof of bulk local mixing uses support growth for both the Laurent matrix and its transpose with inverted shift. The interval version also treats odd lengths. The examples check rings. No assumption of random-matrix statistics enters.

The first manuscript write was at 11:08:13. Run `python -I -B -X utf8 check.py` and compare the result with [output.txt](output.txt). This is an expert-review problem with a local consistency test.

[Research excerpts](trace/original.jsonl) include timestamped search or page results, exploratory computations, file-write excerpts and local checks. They are selective. The outputs for web calls retain returned arXiv links. Exploratory commands may include rejected trials. File-write excerpts show the beginning of a write. Intermediate calculations were not independently recorded beyond the saved tools and paper. Local paths and unrelated metadata are omitted.

## Independent check

At 2026-12-24T19:03:14+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-003655/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T19:28:13+08:00 to 2026-12-24T19:28:14+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
