2026-12-24T11:58:28.1359241Z The product-weight ensemble includes disconnected graphs. Check whether bounded-length rewiring creates an isolated clique with probability bounded below uniformly in the circumference. A mass at scaled displacement zero would forbid the proposed stable-law limit.
2026-12-24T12:05:55.3359514Z Use conditioning on the edges between fixed blocks. In a block with many vertices of full internal degree, fill each missing clique edge by a three-edge switch. Conditioning gives independent probabilities for disjoint blocks. Averaging over block origins and an exponential weight bound should even give a positive density of trapped starts with high probability.
2026-12-24T12:06:46.4656043Z The first switch test picked independent minimal neighbours, which did not exercise the coincidence branch. The revised test takes a common exterior neighbour whenever possible. All degree checks passed for z=3 through 8. A union bound over fixed tilings permits a high-probability density conclusion without adaptively conditioning on the chosen block partition.
2026-12-24T12:11:02.8340852Z The local command python -I -B -X utf8 check.py passed for every z from 3 to 8 and checked exact internal clique walk counts through length 50.

## Independent check

At 2026-12-24T19:55:40+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-005704/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T20:15:47+08:00 to 2026-12-24T20:15:48+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
