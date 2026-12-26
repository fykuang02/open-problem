# Work log for PC-9418

- 2026-12-26. Read the official question and checked the contribution list and all-state issue search. Separate the equilibrium sound coupling of a three-charge closure from the dynamics that could justify this closure.
- Investigate the derivative of the Toda sound speed along an isentrope and the low-frequency contribution to sound memory from a higher Toda integral in a specified nearest-neighbor perturbation.
- The cubic Toda charge alone leaves terms quadratic in momentum. Replacing its potential component by the perturbed bond function removes those terms. Centering the remaining antisymmetric bond product leads to a covariance determinant and separates the tangent perturbation from a generic one.
- Differentiated the sound speed using the gamma shape rather than pressure as isentrope coordinate. A direct sign test on the polygamma expression was inconclusive until the integral bound on the digamma derivative.
- Ran `python -B -I check.py` with NumPy and SciPy. Three isentropes gave couplings 0.100520, 0.152190 and 0.154032. Enumerating four-bond configurations gave defect variances per site 0.0130636800 and 0.0000313561 for the two perturbations at g = 0.12 in the test distribution. Independent Gibbs quadrature verified the overlap at zero pressure and unit temperature.

Review restored the constant factor in the stretch partition integral. It cancels from the entropy. The finite spectral cutoff is stated for the two nonzero defects.
