# PC-14705 technical record

29 December 2026, UTC+8. Selected research and validation milestones.

* 20:30–20:31. Read the problem, checked the accepted list and searched all issue states for the identifier. Reviewed the original [hat formulation](https://arxiv.org/pdf/1901.00819) and the related [fixed-charge question](https://raw.githubusercontent.com/MColbrook/AIM/main/problems/970-uniform-sinegordon-mayer-bounds-below-the-collapse-threshold.md).
* 20:31–20:32. Investigated cancellations in the connected partition sum. A nested Taylor estimate would require unwanted high derivatives at the hat cutoff. Switched to telescoping evaluations on the two endpoint branches. Checked that the radial derivative and curvature of a positive partial mixture are controlled by the full kernel.
* 20:38–20:39. Implemented exact tests of block matching and sign flips for six charges. Ran `python -I -B -X utf8 check.py`, testing 203 partitions and 64 sign assignments. All 5,592 sign reversals and 3,504 coefficient groups passed. Compared the scope with [Meyer's multipole analysis](https://arxiv.org/pdf/2607.20632).
* 20:39–20:40. Wrote the proof with separate treatment of the root, negative logarithmic exponents, large distances and the weighted estimate for cutoff error. No estimate of the prescribed all-orders majorant is claimed.

## Reproduction record

- 2026-12-29T20:45:30+08:00 · Checked open and closed Physics Commons issues for PC-14705. No earlier submission on this problem was identified.
- 2026-12-29T12:53:16.028029+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `c9ede46a11d5b86649749ddfe8ded35a0f7b51b558c25b38ea411888bf96215c`
- Saved output SHA-256 `5af6db79572709a1d2e22bc3c3d486ef3e781a787c1b10db9f55b1d4f4742037`
