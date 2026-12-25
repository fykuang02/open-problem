# Research log for PC-2076

- 2026-12-24 11:05:55 UTC  Read the problem page, contribution index and issue matches. No prior solution to this problem found. The complete rescaled clock band already has too many states for a compact resolvent. To test what mixed local correlations actually see, use spin insertions with a smooth clock window strictly before their gates. The local Gram matrix then uses just diagonal ETH.

- 2026-12-24 11:13:06 UTC  Narrowed the obstruction to a compact heat semigroup on a fixed circle. For local diagonal ETH, growing spin windows can be chosen by a diagonal sequence. Macroscopic smears require a covariance hypothesis, which is not a consequence of fixed-support diagonal ETH. A doubled unitary example on opposite halves provides an exact finite check and a sequence with both properties for the selected eigenstates.

- 2026-12-24 11:13:54 UTC  The length-ten holonomy-channel check gave a minimum compressed heat eigenvalue 0.62661303 and Jensen floor 0.51341712 as checked numerically. The text separates mesoscopic tests, which follow by a diagonal sequence, from the macroscopic test, which requires control of summed covariances.

## Independent check

At 2026-12-24T19:03:04+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-002076/), contribution index and GitHub searches were checked. The search returned 2 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T19:28:10+08:00 to 2026-12-24T19:28:11+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
