# PC-11306 research record

27 December 2026 UTC. Edited research notes.

* 20:11–20:14. Consulted [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011306/), checked the GitHub identifier search and accepted results. No matching issue located.
* 20:21–20:23. Consulted [the scenarios paper](https://arxiv.org/pdf/2109.03063), [the high-dimensional packing paper](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/on-the-hard-sphere-model-and-sphere-packings-in-high-dimensions/230F9C40FC941DA38505046530C2F2A1), and [the spectral gap paper](https://arxiv.org/pdf/2606.28009). Searched for rigorous high-dimensional entropy and activity estimates. Direct estimates of the variance of free volume lose powers of activity.
* 20:23–20:25. Replaced the free-volume estimate by a bound on the count variance via two insertions and a tilt of the activity in one exclusion ball. A uniform bound on the cap of an annulus imposes an unnecessary restriction. The weighted void bound instead controls a union of two balls under the tilt. Checked the spectral threshold normalization, the inhomogeneous Poincaré criterion, Section 7 equivalence and the [glass review abstract](https://arxiv.org/abs/0802.2180).
* 20:25–20:28. Tested the insertion algebra in an exactly enumerated discrete analogue. A first numerical check dropped the third partial ball throughout the upper half of the tilt interval and lost the exponent margin. Keeping its weight and maximizing at the two endpoints restores the margin. See [program](check.py), [results](check_output.txt). Wrote the proof with the explicit continuation argument.

## Final local check

27 December 2026, 20:30–20:32 UTC. The problem-number search of Physics Commons issues using the GitHub API returned no matching issue at the final check. From this directory the command `python -B -I -X utf8 check.py` reproduced [the saved output](check_output.txt) after line-ending normalization. The work remains subject to independent review.
