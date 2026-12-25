# PC-8233 work log

24 December 2026, UTC. [Problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-008233/). The page and prior-issue query was recorded at 11:55:27 by the local lookup script. No matching submissions appeared in the contribution index or GitHub search. The rotation representation and numerical growth conjecture of Tan and Prosen were checked against the paper. At 11:59:00 I counted monomials in a unit quaternion for the repeated exterior rotation. The exploratory ceiling used nine matrix entries for a partial turn.

An initial check at 11:59:20 rejected the overstrong rank-three claim for an incomplete first turn that has already visited retained labels on both sides of the exterior. The amended cases passed at 11:59:26. For a suffix starting inside the exterior, its partial product acts first on the fixed qutrit vector and only three entries are needed.

The stricter count was tested at 11:59:34 with noncommuting rotations. The entropy estimate is a universal upper bound and does not infer a saturation law from the samples.

The first manuscript write was at 12:00:09. Run `python -I -B -X utf8 check.py` and compare the result with [output.txt](output.txt). This is an expert-review problem with a local consistency test.

[Research excerpts](trace/original.jsonl) include timestamped search or page results, exploratory computations, file-write excerpts and local checks. They are selective. The outputs for web calls retain returned arXiv links. Exploratory commands may include rejected trials. File-write excerpts show the beginning of a write. Intermediate calculations were not independently recorded beyond the saved tools and paper. Local paths and unrelated metadata are omitted.

## Independent check

At 2026-12-24T19:55:27+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-008233/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T20:15:47+08:00 to 2026-12-24T20:15:47+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
