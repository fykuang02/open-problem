# H11 research log

2026-12-27, UTC. This log summarizes the calculation and review. The [selected research events](trace/session.jsonl) carry their original timestamps. Their [manifest](trace/manifest.json) describes selection and redaction. Some early numerical trials failed. All final decisions use integer comparisons.

## From tiling to a boundary estimate

* 06:43–06:48. Compared the [review of #9295](https://github.com/OpenRSI-Foundation/physics-commons/issues/9295#issuecomment-8112299195) with [#5660](https://github.com/OpenRSI-Foundation/physics-commons/issues/5660) and the [H13 lower proof](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/tree/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-lower). A direct product of fixed-count boxes gives the bulk lower bound on a finite box. Isolating the outer columns and mixing in one transfer gave the first strict improvement to −0.812800 with trial energy inputs from [#6760](https://github.com/OpenRSI-Foundation/physics-commons/issues/6760). The grand functional in H13 gave a more direct route to −0.811800.
* 06:50–06:56. Checked the order of the tiling and grand minimization steps. Established the single-seam norm and moment using both operator orderings. Adjacent transfers change different local counts. At order two the opposite edges of a square can cover the same vertices. Excluded that ambiguity by requiring a unique perfect matching on the covered vertices.
* 06:56–07:06. Explored positive matrix multipliers and corner constraints with Python, NumPy and SciPy. The unweighted two-transfer truncation gave −0.810117, short of −0.81. Allowing pairs and larger forced matchings gave −0.809500. Enumerated all matchings of two small grids to check the parity argument independently.

## Weighted transfers

* 07:06–07:10. Tested larger corner weights and improved the insertion estimate by explicitly counting short cycles. The corner weight 3/2 and inverse filter parameter 17 worked with integer scales of ten million and one billion. An attempted gain of 0.004265 failed the tested inequalities. Combining a two-column cut with a full perimeter cut at equal weights gave a successful test at 0.004165. Solver output was used only to select candidate rational matrices.
* 07:10–07:19. Verified the weighted degree-two result on 25 boxes and the full matching inequality on an open array of 512 by 512 boxes. The array size enters only through exact counts. The stronger result is −0.808900. An explicit point of the reduced boundary inequalities precludes reaching −0.80 by just retuning the diagonal weights. Two further particle addition and removal tests exclude that point as a physical ground state.
* From 07:21. Rechecked the official H13 file by a byte comparison against GitHub. Independently derived the weighted directed moment, the matched and unmatched contributions and the interpolation coefficients. Added cofactor checks, two L-shaped three-box number mixtures, and direct filtered-state calculations on 2 by 4, 3 by 3 and 2 by 5 grids. Replayed the scripts from clean copies in both modes and tested that both matrix checkers reject two deliberately damaged copies. See [the audit](AUDIT.md).

## Reproduction

Run in this directory, with Python 3.10 or newer.

```text
python -I -B -S verify_all.py
python -I -B -S -O verify_all.py
```

The two modes give the same [output](check_output.txt). Append the path to the pinned H13 Solution.lean for the separate hash check. The [replay report](verification.txt) records hashes and negative controls. All verification scripts use only the Python standard library. The calculation does not use a Monte Carlo estimate, a numerical diagonalization of the large array, or a new compilation of the external Lean project.
