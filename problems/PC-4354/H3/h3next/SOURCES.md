# Inputs and reproduction

The analysis uses earlier public results as specified below. No upstream data are redistributed here.

## Primary inputs

* Jiewen Wang's [#7079](https://github.com/OpenRSI-Foundation/physics-commons/issues/7079) at [d2e8216b](https://github.com/wjw12/hubbard-2d-certificates/tree/d2e8216be7214436e6b59752c5c8da72d0a76362/H03-pair-order-ceiling) provides the single-state construction, plane-wave inequalities and seven rows in five families. Use the two-column entries in its [lines.json](https://github.com/wjw12/hubbard-2d-certificates/blob/d2e8216be7214436e6b59752c5c8da72d0a76362/H03-pair-order-ceiling/lines.json). The 19 source files are checked by its check_ceiling2.py. The certificates include matrix positivity in bounded-error floating-point arithmetic. The scalar comparison in the present directory takes no floating-point input.
* Wang's [#5902](https://github.com/OpenRSI-Foundation/physics-commons/issues/5902) at [e58b8c47](https://github.com/wjw12/hubbard-2d-certificates/tree/e58b8c471eb6e72095ffb4347e4a41e1d5254143/H03-pair-order-ceiling) provides the ergodic argument and fifteen rows in three families, checked by check_ceiling.py from 33 files, with integer arithmetic. Its [lines.json](https://github.com/wjw12/hubbard-2d-certificates/blob/e58b8c471eb6e72095ffb4347e4a41e1d5254143/H03-pair-order-ceiling/lines.json) is the second input. Only the fifth row of its first family is needed in the extended density table. The collective calculation allows all rows.
* The half-filled upper bound −0.480223122 and the density 3/4 upper bound −0.868677209 are from the [energy certificates accompanying #7079](https://github.com/wjw12/hubbard-2d-certificates/tree/d2e8216be7214436e6b59752c5c8da72d0a76362/H03-pair-order-ceiling/energy). The gate parameters in that order are 9/100 and 8/100. These are variational comparisons at their own densities. Conversion to an inequality at a common field uses convexity as in the proof. The 1/2-density energy is unnecessary.
* At 7/8 use the upper bound −0.731892 from [our H13 note](https://github.com/fykuang02/open-problem/tree/d40045f5302f4c243432c1b24165857ce2ed465e/problems/PC-4354/H13), [#13792](https://github.com/OpenRSI-Foundation/physics-commons/issues/13792). The stated forward error hypotheses of that calculation are inherited.
* For the lower line use the OpenRSI Foundation's [H13 lower proof](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-lower/Solution.lean), in particular its grand step, as isolated in [our H11 argument](https://github.com/fykuang02/open-problem/blob/47d05be43057cbbf33afb4d97b48a4073f125020/problems/PC-4354/H11/AFFINE.md). That step bounds every finite open rectangle. Closing its edges changes only a boundary number of terms, so the line passes to every density. The published statement at 7/8 alone suffices for the single target and collective bounds.

## Reproduction

Use Python 3.11 or newer. Pass the two pinned, byte-preserved lines.json files in the order above. In this example `NEW` and `OLD` denote the respective H03-pair-order-ceiling directories.

~~~console
python -IB verify.py NEW/lines.json OLD/lines.json
python -B trade.py NEW/lines.json OLD/lines.json
python -IB ../h3audit/recheck.py NEW/lines.json OLD/lines.json .
~~~

The first two commands take an optional final argument for a fresh copy of the corresponding field partition and slopes. They check the SHA-256 of the original tables and derive the bound anew, without assuming the stored slopes. The third reads the supplied slopes, builds rational majorants by a different route and subdivides the density axis. See [the independent audit](../h3audit/AUDIT.md). All three programs use the Python standard library.

To regenerate coefficients, in the respective upstream directories use the source instructions and compare the decoded family tables against the originals. Regeneration requires the numerical dependencies listed upstream. Do not use optimized Python for the upstream programs. The energy files in the newer directory can be checked separately.

~~~console
python -IB check_ceiling2.py inputs.json --save regenerated-new.json
python -IB check_ceiling.py inputs.json --save regenerated-old.json
python -IB energy/check_upper_exact.py energy/n1.npz 9 100
python -IB energy/check_upper_exact.py energy/n3-4.npz 8 100
~~~

The two original inputs.json files include other trial energies and their own final scalar comparisons. Only the regenerated coefficient tables enter the new proof. No claim of a Lean rebuild is made.

## Replay record

On 30 December the newer checker regenerated all 19 matrix inputs' rational line coefficients. Its output matched the pinned table after decoding JSON. The run set the trial bound at filling 7/8 to −0.731892 and used −0.813065 for the lower bound. Its own coarse final scalar ceiling was 0.21883. The sharper comparison here uses the new rational partitions. The older integer calculation matched all 33 files, including the extra high-field row. The independent [density check](../h3audit/AUDIT.md) covered 5,340 field and density rectangles.

Both exact energy contractions used 67 primes on a 16 by 4 open cluster. The squared norm required 1,281 bits in each case.

| Density | Particles per spin | Rotation parameter | Certified energy upper bound | Completion, Beijing time |
|---:|---:|---:|---:|---:|
| 3/4 | 24 | 8/100 | −0.868677209 | 04:38:09 |
| 1 | 32 | 9/100 | −0.480223122 | 05:09:29 |

These are separate variational states at the stated densities. The [grand energy proof](PROOF.md) uses them via supporting slopes. This replay does not independently certify the upstream floating-point error assumptions, the 7/8 contraction or the Lean development.
