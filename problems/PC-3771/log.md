# PC-3771 work log

24 December 2026, UTC. [Problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-003771/). The page and prior-issue query was recorded at 11:55:48 by the local lookup script. No matching submissions appeared in the contribution index or GitHub search. Appendix E of the source paper was checked for its treatment of polarized families. The matching GitHub issue number 3771 itself concerns a different question, PC-4438. The unresolved case here is the whole interior range below the critical filling.

At 11:57:20 the integer-slope minima were tested on all cells of length three through six at local dimension four. The lack of an interior strict minimum within the move window leads to a three-slope certificate of vacancy.

The full small-chain traversal at 11:57:47 checked the certificate component by component. The probability argument then used the dilute end of a charge-matched product ensemble, large-deviation estimates for long failed tests and a two-charge Fourier conditioning estimate. No numerics are extrapolated to macroscopic chains.

The first manuscript write was at 11:58:39. Run `python -I -B -X utf8 check.py` and compare the result with [output.txt](output.txt). This is an expert-review problem with a local consistency test.

[Research excerpts](trace/original.jsonl) include timestamped search or page results, exploratory computations, file-write excerpts and local checks. They are selective. The outputs for web calls retain returned arXiv links. Exploratory commands may include rejected trials. File-write excerpts show the beginning of a write. Intermediate calculations were not independently recorded beyond the saved tools and paper. Local paths and unrelated metadata are omitted.

## Independent check

At 2026-12-24T19:55:48+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-003771/), contribution index and GitHub searches were checked. The search returned 1 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T20:15:46+08:00 to 2026-12-24T20:15:47+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).

## Revision 2, 25 December 2026

The original eight excerpts truncated both file writes. I exported the relevant tool records from the original session, including the complete vacancy check and proof-writing inputs, then checked the Section 3 heading change against the released manuscript. See the [line guide and limits of the export](trace/README.md). The proof, check and output remain unchanged.

Between 2026-12-25T05:48:36+00:00 and 2026-12-25T05:48:36+00:00 I ran the comparison script and reran check.py. The archived event order, file contents, heading change and recorded scientific output matched. These are revision checks and are separate from the original research events.
