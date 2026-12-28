# PC-90008 research log

2026-12-28 UTC. Selected public technical record.

- 14:37–14:40. Reviewed the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/297), catalog correction [#591](https://github.com/OpenRSI-Foundation/physics-commons/issues/591), accepted records and the pinned proofs of [Zhang and Cui](https://github.com/DelicateNorman/pc-90008/blob/1dd50c23faad9fac3101019175f5cf4d3acfea3c/proof.md) and [Titov](https://github.com/DTitovAI/physics-commons-research/blob/8f646378a3ce38574e7f5ee984b60f447be4578c/pc-90008/proof.md). Checked where the truncation order enters each covariance estimate.
- 14:39–14:41. Searched for finite-time local ergotropy bounds and linear-depth Gaussian transformations. Compared [Hokkyo and Ueda](https://arxiv.org/abs/2406.11112), [the thermodynamic hierarchy, Corollary S6](https://arxiv.org/pdf/2608.31001#page=24), [Jiang et al.](https://arxiv.org/abs/1711.05395), [Bravyi](https://arxiv.org/abs/quant-ph/0404180) and [Alicki and Fannes](https://arxiv.org/abs/1211.1209). This was a targeted comparison.
- 14:41. Documented the fixed-order then large-order limit on disjoint blocks, the block Gibbs comparison, the adjacent rotation schedule and the bounded interaction-picture gate construction. Checked that the same duration limit suffices with and without the record.
- 14:47:31. Ran `python -B -I -X utf8 check.py`. The schedule, entropy and exact rational transfer tests passed, including omission of 131 zero-weight records. Saved [stdout](check_output.txt) with LF line endings.
- 14:49:34. Repeated the isolated run and verified normalized stdout against the saved bytes. The tests cover finite identities only.
- 14:53–14:54. Added explicit error bounds from the path moments and a direct gate count for the block unitaries. Rechecked the norm constraints and the two optimizations. The run at 14:54:52 again matched the saved output.
