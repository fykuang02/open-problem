# PC-10088 research record

2026-12-26. I read the [soft-edge problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010088/) and compared it to [Leblé's bulk DLR theorem](https://arxiv.org/abs/2410.04958), [boundary universality](https://arxiv.org/abs/1710.06493) and the [small-variance rigidity argument](https://arxiv.org/abs/1211.2381). The same-number comparison in a canonical specification allows additive constants in the one-body log density. The edge breaks rotational symmetry and the first two exterior moments must be normalized carefully. The same-number search of Commons submissions returned no match.

I used a Poisson tail decomposition of the finite Gaussian polynomial kernel to control the long tangential correlations. Keeping the radial Gaussian band in the estimate is essential for the rigidity cutoffs. I computed the mean exterior fields before taking the local limit. In particular a circular principal value for the quadratic term contributes a local intensity correction. The [script](check.py) checks the limiting constants by quadrature and differentiation and verifies finite algebra in the exterior expansion and the dyadic estimate. See [output](check_output.txt). The [proof](README.md) is specific to the limiting Ginibre edge. It gives no arbitrary-temperature rigidity or convergence theorem.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
