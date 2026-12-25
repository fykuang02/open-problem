# PC-4274 work log

24 December 2026, UTC. [Problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-004274/). The page and prior-issue query was recorded at 10:42:39 by the local lookup script. No same-problem entry appeared in the contribution or issue searches. Read the context on dimer labels and frozen states.

The initial singular-value tests at 10:44:56 UTC included unequal component sizes, which would invalidate using just two projections, and a qubit example with degenerate overlap. A search among equal-size components at 10:45:05 instead produced a simple squared singular value three for a qutrit example.

The corresponding invariant plane has rank at least two at both end cuts for every nonzero vector. At 10:45:38 the exact polynomial and minor checks agreed. To handle indistinguishable copies at larger size the inert-letter argument uses an intertwining projection, since just finding one poorly labeled invariant subspace would not suffice.

The first manuscript write was at 10:46:09. Run `python -I -B -X utf8 check.py` and compare the result with [output.txt](output.txt). This is an expert-review problem with a local consistency test.

[Research excerpts](trace/original.jsonl) include timestamped search or page results, exploratory computations, file-write excerpts and local checks. They are selective. The outputs for web calls retain returned arXiv links. Exploratory commands may include rejected trials. File-write excerpts show the beginning of a write. Intermediate handwritten calculations were not independently recorded. Local paths and unrelated metadata are omitted.

## Independent check

At 2026-12-24T18:42:39+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-004274/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T19:00:44+08:00 to 2026-12-24T19:00:45+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
