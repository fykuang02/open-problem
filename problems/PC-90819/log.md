# PC-90819 research log

2026-12-28 UTC. Selected public technical record.

- 14:37–14:39. Compared the [original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/6407), accepted records and [Bai's endpoint proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/f5eb88e1e8ca487cfd5e56fe1e11f01fd2bdf98c/pc-90819/PROOF.md). Inspected the earlier critical-point argument and the current [Damböck issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/6885).
- 14:42–14:46. Searched for mixed-field Ising conservation laws, Pauli weight and bounds on the number of active sites. Checked [Chiba's definition of support](https://arxiv.org/pdf/2307.16703#page=2) and the [ray ergodicity theorem](https://arxiv.org/pdf/2112.12730#page=8). Distinguished spatial diameter, weight and the number of flips on one half-line.
- 14:46–14:50. Developed the separated right part calculation and the fixed-support raising-operator estimate. Checked the singleton case, cancellation through the left endpoint, the effect of spectator terms and the crossing bond. Repeated a targeted literature search on off-diagonal support and localized operators. No exhaustive priority claim.
- 14:50–14:52. Wrote the qualitative exclusion and the coefficient bound on intervals ending at order $n\log n$.
- 14:52:49. Ran `python -B -I -X utf8 check.py`. Exact Pauli multiplication gave 6,528 local moves and 385 matching competitors. The raising-operator identity passed for 3,279 words. Saved [output](check_output.txt) with LF line endings.
- 14:53–14:54. Added the fixed-ratio interval strengthening using [Bai's Eq. (2a)](https://github.com/wwwbxy123/physics-commons-solutions/blob/f5eb88e1e8ca487cfd5e56fe1e11f01fd2bdf98c/pc-90819/PROOF.md) and initial spacing of order at most $n/\log n$. The initial word then costs only an exponential factor in $n$.
- 14:54:53. Repeated the isolated run. Normalized stdout matched the saved bytes. The infinite-chain statements are analytic.
