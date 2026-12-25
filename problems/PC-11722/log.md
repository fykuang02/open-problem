# PC-11722 work log

24 December 2026, UTC. [Problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-011722/). The page and prior-issue query was recorded at 11:03:55 by the local lookup script. No matching submissions appeared in the contribution index or GitHub search. The original numerical study of nonlinear energy polynomials and the distinction between block and translationally invariant operators were checked. At 11:12:07 the elementary current calculation gave zero residual and the expected linear asymptotic coefficient 6.53602841036 at the specified fields.

Individual Pauli strings isolate discrete derivatives of the trial coefficients. This permits a compactness argument for the denominator and a separated-string lower bound for the numerator. The diagonal strip is removed in a weak derivative limit, without requiring the gradient energy there to be small.

At 11:12:34 the sparse Pauli tests verified the coefficient extraction and the linear formula through block size 32. The manuscript only compares degrees one and two. Neither the cubic case nor the scaling of the unrestricted minimum follows from those tests.

The first manuscript write was at 11:13:28. Run `python -I -B -X utf8 check.py` and compare the result with [output.txt](output.txt). This is an expert-review problem with a local consistency test.

[Research excerpts](trace/original.jsonl) include timestamped search or page results, exploratory computations, file-write excerpts and local checks. They are selective. The outputs for web calls retain returned arXiv links. Exploratory commands may include rejected trials. File-write excerpts show the beginning of a write. Intermediate calculations were not independently recorded beyond the saved tools and paper. Local paths and unrelated metadata are omitted.

## Independent check

At 2026-12-24T19:03:55+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-011722/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T19:28:11+08:00 to 2026-12-24T19:28:12+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
