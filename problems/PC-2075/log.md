# PC-2075 research log

- 2026-12-24 10:44:11 UTC  Read the problem page and the prior-submission search from the public catalogues and GitHub. No matching earlier solution found. The staircase in the single-clock sector has a directed unitary shift. The energy keeps only the cosine. I will use two spectral legs to expose a same-origin spin autocorrelation, separating opposite winding directions without assuming nondegenerate quasienergies.

- 2026-12-24 10:49:02 UTC  A clock-return Chebyshev filter at mL would mix two senses of circulation. Projecting the degree mL+1 polynomial from j to the neighboring clock site keeps only the forward history for L>2. A comparator with one toggled impurity realizes the same global spectrum using open-chain Ising domain walls as spectator bits. This is a control for false positives from pi pairing alone.

- 2026-12-24 10:50:04 UTC  Ran python -I -B -X utf8 check.py for L=3,4,5 and M=7. The static spectra agreed for each pair. The glass witness was 1 throughout while the impurity values were 0.34693878, 0.26530612 and 0.21632653. The odd-M remainder is essential.

## Independent check

At 2026-12-24T18:41:41+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-002075/), contribution index and GitHub searches were checked. The search returned 2 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T19:00:42+08:00 to 2026-12-24T19:00:43+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
