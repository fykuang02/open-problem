# PC-15654 · Local research record

The starting point was the quantum transition question near the end of [Fan and Zou](https://arxiv.org/pdf/2609.23389). Their factorial moment bound applies to both geometries. [Drogin](https://arxiv.org/pdf/2508.05802) supplies an open-chain estimate with a fixed energy ceiling. I checked the Gaussian normalization, the real diagonal variance and the distinction between a ring and an interval. No result about Poisson statistics alone identifies an intensity profile.

A direct radial estimate for a full ring would depend on its entire volume. Using an open interval instead loses the symmetry needed to gain one factor of volume in the two-level count. The comparison therefore uses two periodic rings sharing an open segment. An intermediate filter initially caused a problem because the source outside the filter cannot be propagated using the compact-energy eigenfunction bound. Matching low-degree polynomials and estimating Gaussian block paths fixes that term. The energy cutoff is removed only after the comparisons, avoiding a loss on every dyadic scale.

I checked radial integration by parts, the size of the angular small-gap event, and the strength of the absolute-value estimate after summing over the final coordinate. The calculation for a fixed matrix averages the start in the block autocorrelation identity. For a fixed start this identity requires expectation. The numerical test uses full matrix powers and a spectral time integral as two checks of the seam terms. The constants in the upper bounds have not been optimized. No claim of a limiting profile or of priority is made.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
