# PC-6101 · Local research record

I read the [existing solution and links](https://github.com/OpenRSI-Foundation/physics-commons/issues/7504), the [finite-step stationarity equations](https://arxiv.org/pdf/cond-mat/0301066), the [continuum response calculation](https://arxiv.org/pdf/cond-mat/0408088) and the [SK finite-size argument](https://arxiv.org/pdf/0711.3445). The continuum estimate and the heuristic periodic exponent already appear in the prior discussion. I focused on the inverse at the discrete stationary point, including the order of limits, and on detecting which direction of a self-energy couples to the uniform observable. PC-6102 instead concerns a droplet mechanism and individual small-gap statistics.

I checked the sign of the remaining diagonal in two ways, by subtracting the minimum kernel in the analytic derivation and by differentiating the original finite hierarchy directly. The displayed pole is in the longitudinal matrix itself. An estimate of a replicon eigenvalue in isolation would not determine its residue. I also compared the sector with a uniform wavefunction and one with the product of the first Dirichlet sines. The latter uses boundary conditions on fluctuations that are an explicit additional hypothesis.

The script tests eight hierarchy depths, both signs of the bare mode, stable shifts, a point close to the pole, and a family where level mixing removes the pole from the uniform contraction. Run `python -B -I -X utf8 check.py`. It is a finite-matrix check of the formulas. The assumed spatial stability bounds, replica prescription and proposed hierarchy depth have not been established for a microscopic finite box.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
