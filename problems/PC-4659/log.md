# PC-4659 research log

AI-assisted work summary, with selected checks and timestamps. This is not a session transcript.

2026-12-30T00:47:17+08:00 · Queried all issue states for PC-4659 and checked the problem against the accepted collection. No earlier solution to PC-4659 was identified in the accepted list or the all-state issue search.

2026-12-30 00:51 +08:00 · Checked the initial projection convention against Fig. 3. A bound from the terminal radius alone discards the nearest-hole scale. Kept its subtraction in the displacement estimate and counted candidate vertices. Used a budget cutoff depending on excess above the target to make its integrated cost bounded.

2026-12-30T00:56:39+08:00 · Verified the argument against the sources below and ran `python -B -X utf8 check.py`. The calculation checks the explicit logarithmic bound and integral majorant on a finite grid. It does not simulate VA trajectories. The complete numerical output is in [check_output.txt](check_output.txt).

[The geometry of jamming algorithms in the random Lorentz gas](https://arxiv.org/abs/2410.05784), Fig. 3 and the accompanying initial projection and edge definitions. The proof below uses empty circumsphere counting and the squared-radius budget, without a statistical independence assumption on the successive vertices.

Limitation. For quadratic and cubic budgets the leading upper coefficients are 3/2 and 2. The estimates grow with d, so they neither prove constant limiting densities nor compare optimal local policies at constant order.

## Reproduction record

- 2026-12-30T00:58:12+08:00 · Checked open and closed Physics Commons issues for PC-4659. No earlier submission on this problem was identified.
- 2026-12-29T17:00:48.874903+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `1a42af68f63756b84661ff14614807b92c681653eb6c31e3688206832f5e1f8d`
- Saved output SHA-256 `c67ceb8d49f1352e3b4af70d06694530e29801d2ea971b4d6152a4ff7b27b8de`

## Review follow-up

2026-12-30T17:55:19+08:00 · Compared the center-volume and radial factors with the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13999#issuecomment-8208404531). Derived the circular-spacing check and changed both the prefactor and the excess threshold in the test.

Re-ran the local check with Python in isolated mode. Exit status 0. [Current output](check_output.txt). The earlier entries refer to the original version.

- Program SHA-256 6256202c5c41b2aaf14ff49dd51b3cafcb3bc932f68b6e9c81e492f00c5ff661
- Output SHA-256 04c93acadb0d2458e1ebf7aac9c525e4597368652881be5ee49675cba1a4c213
