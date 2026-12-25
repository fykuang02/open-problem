# PC-5455 research log

- 2026-12-24 10:44:14 UTC  Read the problem page and the prior-submission search from the public catalogues and GitHub. No matching earlier solution found. The left mode controls the growing case after removing overall loss, but the zero-imbalance reference is oscillatory. Replacing a mean of ratios by a ratio of means is unsafe. I will instead bound how often the end-to-end matrix element is tiny using a frequency at the edge of its support.

- 2026-12-24 10:44:36 UTC  After the imaginary gauge, averaging the mean distance from the right edge can use Jensen twice. The exponential moment is bounded by a polynomial divided by the squared corner amplitude. Averaging its log costs at most order log N by retaining one exposed frequency on the phase torus. The singular values come from a bidiagonal matrix. For the real-angle modes the endpoint lower bound follows from |sin(j theta)| <= j sin(theta), bypassing the need for a level-spacing estimate.

- 2026-12-24 10:45:19 UTC  The first finite check failed at the critical imbalance. The last diagonal of B*B is missing b^2, so the test constant ab for the Dirichlet form was too large. Expansion leaves endpoint coefficient b(a-b), which suffices for an inverse-square lower bound.

- 2026-12-24 10:46:26 UTC  The corner coefficient needs the factor (a/(a+b))^2. I corrected both the bound and its check and reran python -I -B -X utf8 check.py. The finite gauge and distance inequalities passed. For d=0.45, r=0.8 the dominant-mode polarization was 0.026746 at N=36. The phase sample is a sanity check only.

## Independent check

At 2026-12-24T18:42:23+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-005455/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T19:00:43+08:00 to 2026-12-24T19:00:43+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
