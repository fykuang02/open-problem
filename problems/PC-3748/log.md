# PC-3748 · Local research record

I compared the physical and dimensionless phase normalizations with [the original work](https://arxiv.org/pdf/2303.03275), including the variance of the real noise. In the first pass I used a half-variance convention. Cross-checking the factor of two in the complex equation against the single-mode linewidth fixes B=1 in the phase equation. I reran every table and the optical test with this normalization. The original linewidth simulations already resolve a nonmonotone feature. The new calculation tests its source by separating the stochastic drive of the average phase, the integrated noise of the first pair inside the nonlinear system, and the result of actually retaining just that pair. The [later RG analysis](https://arxiv.org/abs/2607.15784) addresses different observables.

The phase at a point includes an endpoint term. I kept this term in the optical simulation and integrated the spatially uniform Brownian term exactly. For the variance time I checked the stationary recursion against the uncoupled result, included the change of the stationary law at second order, and evaluated the finite-lag bias diagnostic by doubling the covariance window. Omitting the change of stationary law would mimic a Gaussian invariant measure that is only justified in the matched KPZ case.

The pilot run identified the crossover region and the need for paired lengths. The retained runs use new seeds and longer records. The central contrast is across 6.75 and 10 characteristic lengths. The direct optical slopes have larger error bars, in particular on the recovery side. The numerical data establish neither an exact turning point nor an infinite-mode bound. There is no use of phase slips, open boundaries or a fitted effective viscosity.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
