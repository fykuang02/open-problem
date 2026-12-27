# PC-91061 research record

I compared [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9406) with [Soga, #10147](https://github.com/OpenRSI-Foundation/physics-commons/issues/10147) in the final all-state search. My initial endpoint argument by opposite dilations gives the same invariant. Soga's Section 6 excludes the divergence condition I initially considered, so I discarded that criterion. I retain the explicit edge and endpoint bounds.

In the [comparison proof](https://github.com/gawakkyu0603-bit/physics/blob/a7160f2e1a41cf44d7300305f1c13fa623fc3cd5/OpenRSI-Physics/physics-commons-pc91061/solution.md) I checked the contact kernel, the dual support equality, the dyadic bound and the density normalization. The new theorem uses those results as cited inputs. The rescaled signed difference has at most one profile up to a constant by the contact equations. I tested the dual equality with a smooth cutoff to remove this constant, tracking uniformity at both integration tails and the boundary at zero. I then checked sign propagation and the first-moment argument separately. The conclusion is for continuous compactly supported tests. It does not assert setwise convergence at sharp moving endpoints.

The symbolic checks below test the tail antiderivative, its integral with the limiting weights, the tilted derivative condition for several primitive orders, and the independent endpoint perturbation. They do not establish the analytical compactness assertions or resolve uniqueness. The problem specifies expert review.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
