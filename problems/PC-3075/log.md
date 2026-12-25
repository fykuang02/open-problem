# PC-3075 work log

24 December 2026, UTC. [Problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-003075/). The page and prior-issue query was recorded at 11:02:54 by the local lookup script. No matching submissions appeared in the contribution index or GitHub search. The starting point was the compressed triple algebra in Moudgalya and Motrunich. The initial three-site calculation at 11:03:57 gave an eight-dimensional local tower and a rank-19 complement. A linear system of rank 12 produced a nonsymmetric two-site term whose differences telescope on that tower.

The overlap test gave all nine elementary one-letter maps. The manuscript reduces this to sliding two shared zeroes and composes the resulting register operations to span the full matrix algebra. The characteristic polynomial then supplies explicit scalar coefficients without assuming a dimension formula for the common kernel.

At 11:06:17 an explicit listing of the open ground vectors exposed errors in the transcription of two basis vectors in the initial text. The corrected list is used in the manuscript. The exact local and cyclic tests were run again at 11:06:29.

The first manuscript write was at 11:06:10. Run `python -I -B -X utf8 check.py` and compare the result with [output.txt](output.txt). This is an expert-review problem with a local consistency test.

[Research excerpts](trace/original.jsonl) include timestamped search or page results, exploratory computations, file-write excerpts and local checks. They are selective. The outputs for web calls retain returned arXiv links. Exploratory commands may include rejected trials. File-write excerpts show the beginning of a write. Intermediate calculations were not independently recorded beyond the saved tools and paper. Local paths and unrelated metadata are omitted.

## Independent check

At 2026-12-24T19:02:54+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-003075/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T19:28:13+08:00 to 2026-12-24T19:28:13+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
