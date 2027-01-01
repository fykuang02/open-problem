# H19 inputs and scope of certification

## Energies at density 7/8

Both estimates use $e(7/8)\le-0.731892$ from [#13792](https://github.com/OpenRSI-Foundation/physics-commons/issues/13792), with [pinned materials](https://github.com/fykuang02/open-problem/tree/d40045f5302f4c243432c1b24165857ce2ed465e/problems/PC-4354/H13). Both inherit that calculation's binary64 forward-error assumptions.

For the lower bound use the Foundation [H13 proof](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-lower/Solution.lean#L11395-L11480) and its [parameter choice](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-lower/Solution.lean#L23764-L23768). The order-64 certificate uses $e(7/8)\ge-0.813065$. The contact argument also needs the grand-canonical inequality at a specified chemical potential, as [explained in the proof](h19/README.md#1-energy-inputs-and-the-supporting-interval). Neither the Lean project nor the H13 strip contraction was rebuilt in this replay.

## Extra inputs for the order-64 certificate

Two upper bounds come from Jiewen Wang's [#7079](https://github.com/OpenRSI-Foundation/physics-commons/issues/7079) and the [pinned exact energy checks](https://github.com/wjw12/hubbard-2d-certificates/tree/d2e8216be7214436e6b59752c5c8da72d0a76362/H03-pair-order-ceiling/energy). The prior replay on 30 December used 67 primes for each 16 by 4 open cluster and obtained $e(1)\le-0.480223122$ and $e(3/4)\le-0.868677209$. To repeat those checks separately in the pinned H03-pair-order-ceiling directory, follow its dependency instructions and run

~~~console
python -IB energy/check_upper_exact.py energy/n1.npz 9 100
python -IB energy/check_upper_exact.py energy/n3-4.npz 8 100
~~~

The local operators and multiplier data come from Xinyi Bai's [#10485](https://github.com/OpenRSI-Foundation/physics-commons/issues/10485) at [44d100182c536de03935a934a8840cd61bbde49a](https://github.com/wwwbxy123/physics-commons-solutions/tree/44d100182c536de03935a934a8840cd61bbde49a/pc-4354-h19). Use that pc-4354-h19 directory for H19_SOURCE in [the replay](../h19local/README.md#reproduction). Only the three files below are read. [inputs.py](../h19local/inputs.py) checks their Git blob IDs before decompression. They remain in the upstream repository.

| File under certs | Git blob ID |
| --- | --- |
| loc_lo.h19l.xz | 51b89f06714185948eb1dd95a3747375d3fae658 |
| loc_pk.h19l.xz | 4f533f710e80dc5dae06da2d0cb886b2ad55c77f |
| loc_hi.h19l.xz | b89aa86c1ea32fead4bc929ff200c0a7c2579ae4 |

We checked the Git objects for these files and for the proof, common header and local verifier cited in [the algebra audit](../h19l_review/ARROWS.md). The numerical ceiling of #10485 is used only for comparison. The new tests select dyadic multipliers using the supplied floating-point data and verify the resulting inequalities with integer and rational operations. The finite checks leave the infinite-volume estimates and the input assumptions above for expert review.
