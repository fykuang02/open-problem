# PC-6670 · Research and verification record

Local analysis, 2026-12-26. Scope is the interior ballistic rays of the equilibrium zero-field projected Hubbard chain at strictly positive temperature, including the diffusive center. No inference about finite repulsion or low-temperature uniformity in time.

## Literature comparison

The [thermal convolution argument](https://arxiv.org/pdf/2605.19450) suggests testing positive-kernel reasoning beyond the putative change of rate. The [Hubbard spin determinant](https://arxiv.org/pdf/2301.13840), especially Eqs. (77)–(82), supplies a benchmark for the counting exponent and central Gaussian. [Earlier PC-6670 work](https://github.com/OpenRSI-Foundation/physics-commons/issues/7168) gives the harmonic transported-color example. The current calculation treats a different microscopic model and obtains the finite thermal shift of the tilted Hubbard determinant and its spin coefficient. Related local work on propagation of higher-point functions or equal-time Euler limits has different observables. No claim of priority for the determinant, central diffusion, or the existence of amplitude nodes.

## Independent checks

Run <code>python -B -I -X utf8 check.py</code> with NumPy and SciPy. The saved output uses one BLAS thread.

1. Enumerate the $3^L$ physical basis and evaluate the spectral traces on two small open chains. Compare with the four distinct pairs of cuts before translation invariance. The two independent constructions agree within $2\,10^{-11}$, including both complex-time boundary values.
2. Integrate the ray functional separately across the velocity thresholds and Fermi points. Locate a phase zero near the low-temperature prediction and evaluate the ratio at a larger scaled speed. A root search in a bracket checks the scale, without proving that a root is first.
3. At fixed $\beta=5$, $u=0.7$, compute the spin coefficient in larger finite boxes. For each pair of cuts multiply the determinant numerator on the right by $e^{zQ}$. This gives $e^{-z\,{\rm rank}\,Q}\det(1+(e^z-1)K)$, with $K=\sqrt{f}P\sqrt{f}+\sqrt{1-f}Q\sqrt{1-f}$ at the midpoint and $K=fP+(1-f)Q$ at one time boundary. Take the real part of the latter integral. More Fourier points than sites suffice since the full spin integrand is a Laurent polynomial in $e^z$ with label differences between minus and plus the box length. Two half-widths $3t+14$ and $3t+26$ and two grid sizes check the sign change and sensitivity to boundaries at the listed times. The finite ratios show a sign change. They need not converge monotonically. This double-precision test alone does not certify exponentially small correlations in the thermodynamic limit.

The isolated run was repeated with one BLAS thread and every printed line matched the record. The extra convolution estimate uses the negative sign and the derivative at fixed position. It does not extrapolate the numerical times.

## Analytical review

Checked the factor $1/4$ from spin-list averaging, the opposite left-cut difference, and the chemical potential shift by direct finite-dimensional traces. The spatial cut perturbation is integer-valued in position. The proof of the temporal ratio differentiates at fixed position and applies analytic continuation only after establishing determinant convergence. The Fourier argument controls the shifted *numerator* even where its unshifted counterpart vanishes. Root-scale and velocity-edge estimates are taken after the thermodynamic and ray limits. At a cosine zero the next asymptotic for $C$ remains open.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
