# PC-2092 research record

2026-12-26. I read the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002092/) and checked the unnormalized model, spherical Laplacian and local-limit motivation in [Bouin and Frouvelle](https://arxiv.org/pdf/2604.05927). I also checked the scope of [kinetic Vicsek well-posedness and mean-field approximations](https://doi.org/10.1137/21M1405885). No same-number submission was identified in the supplied search.

I used a nonlocal independent reference to avoid multiplying a deterministic smoothing error by the particle count. The key estimate conditions a Poisson cloud on its total population only after local bounds and spatial coloring. This permits counting the number of interaction volumes in path entropy. The conversion from entropy to an exit probability costs another inverse volume. The proof therefore leaves the sparser regime open.

The [test](check.py) compares a scalar compensated generating function against a direct sum, verifies the occupancy cap and coloring including torus seams and checks the two distinct thresholds. The [output](check_output.txt) accompanies the [argument](README.md). The checks do not establish the limiting theorem.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
