2026-12-24T11:58:27.3506345Z Compared the source on the Gaussian Nishimori line with one-dimensional Peierls geometry. For a fixed flipped contour the annealed spin law can be written using a symmetric centered Gaussian density divided by the partition function. The ratio estimate needs an upper bound on the tilt on agreeing cut edges and a lower bound on the tilt on disagreeing ones.
2026-12-24T11:59:10.2978191Z A direct shift of cut variables gives the upper exponent 4 times the agreeing edge signal and the lower exponent one half times the disagreeing signal. This avoids a log-concavity theorem. Group greedily paired intervals by wall distances at most M times the smaller squared mass. Estimate the aggregate density of smaller contours near each surviving wall, including intervals touching the free boundary.
2026-12-24T12:01:04.6414827Z Used the merge tree to bound the product of gaps between consecutive walls and then counted flip sets. The finite checks cover 52813 subfamilies and a free-boundary test containing separated contours of unequal mass. The resulting sufficient value beta=20 has a substantial margin.
2026-12-24T12:11:11.0442174Z The local command python -I -B -X utf8 check.py passed for 52813 interval subfamilies. At beta=20 the geometric series evaluates to 4.517814e-16.

## Independent check

At 2026-12-24T19:56:01+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-015449/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T20:15:47+08:00 to 2026-12-24T20:15:47+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](https://github.com/fykuang02/PC-15449/blob/e1d5a50d96166107d8765a195ac373c426ca32ad/trace/README.md).

## Review follow-up · 2027-01-02

[Review by Xiao Huang, #18812](https://github.com/OpenRSI-Foundation/physics-commons/issues/18812). The reviewed tag now has an explicit full commit reference. The consolidated source tree matches the import record. I checked the model normalization against the archived problem card and consulted Okuyama–Ohzeki v2, Theorems 1–2, the contour discussion in Cassandro et al. v2 and Chapter 14 of Pei. I added source locators, elementary scalar estimates and an exact-arithmetic finite test. The original script and the additional test ran under CPython 3.14.0 with the commands in the README. The original output agreed after normalizing line endings. The second program checked 132,762 subfamilies through size 13. Both checks are finite.

Prepared with GPT-6 via Codex. The original fixed version remains accessible. This note records a revision and does not replace the original research history.
