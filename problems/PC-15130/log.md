# PC-15130 · work record

2026-12-24T19:03:06+08:00 — Retrieved the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015130/) and searched the index and GitHub. Listed solutions: 0. Search issue numbers: [].

2026-12-24T11:05:20.072+00:00 — Identify a fixed-record replica observable before averaging. The literal log becomes minus infinity with nonzero probability. Check a finite-rank-survival definition and an exterior-power ratio, with power sums to remove dimension-dependent endpoint entropy.

2026-12-24T11:10:36.972+00:00 — The finite rank collapse makes the literal unconditional mean logarithm singular. Use ratios of antisymmetric contractions at two adjacent replica orders on a surviving segment. Principal minors and cycle traces give independent evaluations. A power of order L controls entropic prefactors even when t is merely much larger than L.

2026-12-24T11:10:37.170+00:00 — Ran python -I -B -X utf8 check.py. The saved [output](output.txt) is a local consistency test. No official checking program is supplied.

2026-12-24T11:13:12.565+00:00 — The first one-projector check had a flat nonzero spectrum. Insert two further projections with intervening random gates to exercise unequal gaps. Compare the three powered contractions with the actual squared singular spectrum. The printed values omit division by segment length on both sides.

2026-12-24T11:13:12.764+00:00 — Ran python -I -B -X utf8 check.py. The saved [output](output.txt) is a local consistency test. No official checking program is supplied.

## Independent check

At 2026-12-24T19:03:06+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-015130/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T19:28:18+08:00 to 2026-12-24T19:28:18+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).

## Revision 2

In response to [the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6560#issuecomment-8035235510) I checked the [bibliographic record for Oseledets (1968)](https://www.mathnet.ru/eng/mmo214) and verified the exterior-power formula in [Viana, Remark 1.6, Eq. (9)](https://w3.impa.br/~viana/out/CS.pdf#page=4). I also checked the main-text squared-singular-value convention and Supplement (S11)–(S14) of [Zabalo et al.](https://arxiv.org/pdf/2107.03393#page=9). The revision distinguishes exterior-power growth and Gram–Schmidt volume factors from the finite-depth trace ratio estimate. The claim is confined to the microscopic spectral rewriting. Ring-wide replica seams give no operator identification or numerical scaling dimensions. The algebra test is unchanged.

From 2026-12-25T05:44:52.556309Z to 2026-12-25T05:44:52.759206Z I ran `python -I -B -X utf8 check.py` in the problem directory. The command exited successfully and reproduced [output.txt](output.txt) line for line. The original research trace is unchanged.
