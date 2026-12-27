# PC-8527 research record

27 December 2026 UTC. Edited notes.

* 20:12–20:14. Checked [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008527/), accepted results and issue search. No matching submission found.
* 20:20–20:22. Read the relevant portions of [the model survey](https://arxiv.org/pdf/1708.00058), [the planar percolation paper](https://arxiv.org/abs/2508.20917), [Taggi](https://arxiv.org/pdf/1806.09360), [Glazman and Manolescu](https://arxiv.org/pdf/1810.11302), and [the honeycomb connective constant result](https://arxiv.org/pdf/1007.0575). Considered using disjoint face sets. Counting all touching interior faces by Euler's relation suggested that allowing adjacent faces may recover most of the loss.
* 20:28–20:30. Checked why a fully alternating hexagon spoils a direct adjacent-face argument at small n. Excluding selected triples blocks this possibility. Derived the edge bonus and coefficient estimates. Ran [the checks](check.py) with Python 3.14, producing [the output](check_output.txt), and wrote the small-fugacity proof. The constants do not reach the proposed critical point.

## Final local check

27 December 2026, 20:30–20:32 UTC. The problem-number search of Physics Commons issues using the GitHub API returned no matching issue at the final check. From this directory the command `python -B -I -X utf8 check.py` reproduced [the saved output](check_output.txt) after line-ending normalization. The work remains subject to independent review.
