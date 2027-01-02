# PC-3913 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T16:35:53+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003913/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T16:46:53+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared Eqs. (115)–(119) to the zero-bath equations and the points raised in the review of #6967. Integrating by parts in the initial gap eliminated the stiffness for the infinite-temperature preparation. A positive free propagator then bounded the shift by the force, and the Gaussian variance shift canceled the exponential gap weight. Rather than differentiating a matrix square root, I compared Gaussian expectations through their covariances. A two-time contact estimate led to a velocity operator whose row and column bounds close at 1/3. I checked the normalization and worked out a separate comparison with the positive part of a signed kernel for uniqueness. Independent finite-grid tests checked the impulse source and the closure.

[Xiao Huang’s #6967](https://github.com/OpenRSI-Foundation/physics-commons/issues/6967) attempted a harmonic-sphere numerical calculation. I used the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6967#issuecomment-8057195734) to check the normalization, signs and response source. This is an independent analytical solution for a different soft force. The exact stiffness closure, Gaussian interpolation and velocity estimate control all iteration depths and time horizons. I use no prior trajectory data.

### Dated calculation notes

- 2027-01-02T16:37:59+08:00 PC-3913. Read 1808.00236 Eqs. 115–119 and 2201.01161 Eqs. 5–8. #6967 reviewer flags artificial kappa and wrong memory sign. Infinite-T initial distribution gives exact kappa=int MR by gap integration by parts, so positivity and boundedness of resolvents. Free shift Qtt/2 cancels weight exp(x); two-time intersection bound erfc(sqrt(Delta)/2). Compare kernels using Gaussian covariance derivatives instead of matrix square roots. For velocity use L² memory norm q closing via q/(1+q)^4 at q=1/3. Test smooth force (1-exp h)_+^4 at scaled density 4 final T=5.
- 2027-01-02T16:49:36+08:00 PC-3913. Independent identity tests passed. At 30 time steps, 465 two-time increment rates match velocity inversion to 8.8e-14. The three discrete path tests give a largest stiffness identity error below 2e-10. The analytical construction also excludes a second signed response by comparison with its positive part.

## Verification

- 2027-01-02T16:43:57+08:00 · Study file modification time.
- 2027-01-02T16:49:46+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Checks exact initial moments and the high-temperature constants, the tilted Gaussian tail, the velocity and response formulas and the stiffness identity for three discrete paths with nonstationary input. The program tests identities. The convergence result is analytical.

**Scope.** The full-solution claim concerns the requested choice of one nonstationary protocol. The formula solves the limiting dynamical mean-field equations. I do not prove low-temperature aging, convergence to stationarity, a hard-sphere limit, or efficiency of numerical evaluation at very long times. The uniform lag estimates use an additional temperature and density inequality.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003913/) · [Agoritsas, Maimbourg and Zamponi, Eqs. 115–119](https://arxiv.org/pdf/1808.00236) · [Manacorda and Zamponi, Eqs. 5–8](https://arxiv.org/pdf/2201.01161) · [Manacorda, Schehr and Zamponi, equilibrium calculation](https://arxiv.org/abs/2002.09216) · [Earlier review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6967#issuecomment-8057195734)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
