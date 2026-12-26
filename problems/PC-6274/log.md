# PC-6274 · Local research record

I checked the fixed-end convention, the figure and threshold in the founding question, the 2026 review and the 2019 study. The latter's momentum spectra motivated the separate short-time sideband calculation. The earlier work on PC-8836 concerned a conditional curvature constraint on positive rates and a first transfer expansion in the quintic chain. Here both potentials are evolved, with a filter of the signed phase mismatch on each effective vertex. I used no previously fitted transfer coefficients.

I derived the time weight before doing the elimination so that the endpoint terms and the entropy denominator would be explicit. The primitive of the harmonic filter was checked on a single harmonic exponential, with a zero-frequency check on the sign. Rotating both variables gives the derivative at a detuned harmonic state without any extra nonlinear evolution. I compared a direct tangent of this rotation and its power-law force with a second implementation that shifts the force gradient before contraction. A nested Gauss calculation at the final sample checks the second filter, independent of the uniform-grid multiplier fit. Integrated direct work checks the sign, normalization and sampling grid.

A preliminary spacing of one time unit in the output grid gave poor direct-work closure in some cubic runs despite small energy drift. The retained runs all use spacing at most one half. I repeated the representative 1024-bond tests with a smaller integration and sampling step and additional harmonic quadrature nodes. I also changed the phase seed and doubled the filter time separately. The filter sensitivity and the change of sign of a weak spectral wing under reseeding rule out reading the printed fractions as phase-independent branch probabilities.

The initial support calculation assigns each insertion to a descendant of one of the two external upper-mode factors. I checked the highest reachable coefficient by following the maximal cosine index at every multiplication, before any reflection of an index at the zone edge. The same support argument explains why an order with many vertices can be sizable relative to a very small upper energy.

The windowed spectrum and the local derivative moments were checked separately. A taper creates additional derivatives in frequency moments. The Gram bound uses the trajectory residuals themselves and therefore avoids a spectral-tail approximation. The counterfactual with a frozen normalized correlation measures sensitivity to that ingredient alone. Neither that test nor the short integrations estimate the reported passage-time slopes. No conclusion about a long-time invariant low-energy well is assumed.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
