# PC-14875 research record

The [official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014875/) requires expert review. The all-state same-number search returned no matches. Literature checks included [Bourgade's survey](https://arxiv.org/abs/1807.03031), the [complex Gaussian delocalization theorem](https://arxiv.org/abs/2507.20274), [Aizenman and Warzel](https://arxiv.org/abs/1412.3681) on the rank-one criterion and [pre-localized amplitudes](https://arxiv.org/abs/cond-mat/9507091). The latter is a physical motivation. No growing-bandwidth theorem is applied to the fixed-range real ensemble.

A bound on every component would imply the participation test, but unusually small incident bonds in the stated Gaussian law obstruct that route. The [analysis](README.md) conditions only on one site's marks at a time and uses expected bad counts, since neighboring minor spectra need not be independent. A second argument integrates the deleted diagonal at fixed energy. It gives a lower tail for the spectral mass carried by high amplitudes and a distinct two-direction sufficient condition for the requested participation number. The latter remains unverified and no level-statistics limit is claimed.

Run `python -I -B -X utf8 check.py` with NumPy. On a four-by-four-by-four torus with Manhattan bandwidth one the [test](check.py) compares the prescribed eigenvalue and site derivative identity with direct diagonalization at 57 points, checks the midpoint matrix bound, and tests nine deliberately weakened coupling windows. [Output](check_output.txt) records these finite checks. They do not test the asymptotic frequency of weak bonds. This technical record omits full session traces.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
