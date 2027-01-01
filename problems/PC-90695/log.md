# PC-90695 · Research and correction record

The [original record](https://github.com/fykuang02/open-problem/blob/6a0f278453b4ed8c56069011e8652b3eaee9b17c/problems/PC-90695/log.md) preserves the initial derivation and run. It is superseded for the numerical claim. The initial work used the path estimate and temperature tests from #5989, lifted angles about the field and separated a continuous excess term from an antipodal correction.

## Correction on 1 January 2027

The [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17999#issuecomment-8281316926) identified the factor mismatch. Equation (2) contributed $2\beta$ while the original two-sample estimate used $8\sqrt\beta$ times one exponential. The old code effectively used only half that product. With the original estimates and full factor the bound would exceed one. The old calculation also used an integer zero in a maximum followed by division, which could introduce a float in the integrand.

I used the reviewer's suggestion to compare the opposite angle with the field direction. Conditional on the same local vector, assign the two sides different gaps, sum the densities, and only then average over neighbors. The two-sample union estimate remains explicit. This retains $H\ge11.5$ as a partial result. The small-temperature and weak-disorder questions outside the claim are unchanged.

The new code uses rational zeros, explicit checks on the bracket for $\pi$ and separate upward rounding for the two signs. The second program uses a different Taylor recurrence, twice as many cells and one upward rounding per cell for the sum. Neither calculation samples the inverse temperature. The sign of the derivative of $\beta^{3/2}e^{-\beta d}$ controls the full half-line for each verified lower gap $d$.

## Reproduction

The following local runs used Python 3.14.0 with assertions enabled. Decimal printouts are for readability only.

~~~text
python -I -B check.py
intervals 797
5A/H upper bound 169/230 rounded 0.7347826087
5c_Q upper bound 55146240611/250000000000 rounded 0.2205849624
5c_R upper bound 15908201043/500000000000 rounded 0.0318164021
5c upper bound 2270523138419/2300000000000 rounded 0.9871839732

python -I -B fine_mesh.py
intervals 1594
upper bound for 5c 226087278772699/230000000000000
5c < 0.984
~~~

This is a selected technical record of AI-assisted work and local tests. The programs verify the numerical bounds, leaving the mathematical reduction for review.
