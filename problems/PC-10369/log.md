# PC-10369 research record

27 December 2026 UTC. Edited research notes, no full conversation attached.

- 19:09–19:11. Consulted [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010369/), Commons status and GitHub issue search by identifier. No matching submissions were found.
- 19:17–19:20. Searched for rigorous bounds and checked the distinction between infinite-volume Poisson loads and the periodic loading experiment. Consulted [Hough, Jerison and Levine](https://arxiv.org/pdf/1703.00827), [Levine](https://arxiv.org/pdf/1402.3283) and the [simulation comparison](https://arxiv.org/abs/1001.3401). Considered harmonic characters but they would require quantitative control of the class distribution.
- 19:20–19:23. Used an independent array of recurrent boxes to get an injective count with block concentration, then conditioned on total load. The height-range variance bound was ineffective at 2.60. At 2.63 it works. Looked up [wired convergence](https://arxiv.org/abs/1405.5397) and the [one-site](https://arxiv.org/pdf/1207.6074) [formulas](https://arxiv.org/pdf/1707.09296) to improve this.
- 19:23–19:27. Checked the entropy inequalities with rational arithmetic in Python 3.14, including the unbounded tail. [Program](check.py) and [results](check_output.txt). Wrote the proof and noted the obstruction at the driven density. No simulation was used to bound the threshold.

## Final local check

27 December 2026, 19:30–19:32 UTC. The problem-number search of Physics Commons issues using the GitHub API returned no matching issue at the final check. From this directory the command `python -B -I -X utf8 check.py` reproduced [the saved output](check_output.txt) after line-ending normalization. This is a local calculation, subject to independent review.
