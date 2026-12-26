# PC-7157 · Research record

The added dissipation check uses both acoustic signs and both powers of the flux weight. The weighted fractional regularity permits pairing the singular conservation law against the action correction. In the potential functional one must integrate over space before taking the low-frequency limit. The first-order term has zero mean in the travel distance, whereas using absolute values too early gives an unintegrable bound. The strictly convex representation gives a second verification of uniqueness.

Read the review on oscillator chains, the singular linearized derivation by Mellet and Merino-Aceituno and the recent work near nonsingular Rayleigh–Jeans equilibria. The question uses the vanishing-chemical-potential case. The working measure keeps all nontrivial resonances and the conventional wave-action invariant. This differs from the modified Umklapp rate in PC-7149 and the homogeneous threshold problem in PC-8835.

The key choices were projection of the reciprocal energy and the retention of two acoustic directions. Dropping the projection coefficient at the first step would lose the correction even in the linear answer. It survives on a layer of width delta although the coefficient tends to zero in the bulk. The other three legs are controlled separately by the two positive compact kernels. The simple weighted comparison used away from zero loses a frequency ratio on much softer legs, so I added the explicit integrals for both bare kernels.

A second pass separated ordinary temperature compactness from potential oscillations in the projected wave-action coefficient. The Fourier cone estimate for the latter only bounds high scaled temporal frequencies. A nonzero fixed scaled frequency could remain, so (9) is an explicit additional hypothesis. Uniform bounds for the normalized energy remain a substantial hypothesis too. To avoid a time-derivative assumption on the layer itself, sample whole fast trajectories. The wave-action constraint is taken only after separately treating small and large frequencies. The bulk logarithm couples to the derivative of mean energy and vanishes by the energy law.

The check compares a periodic optical quadrature to forward affine transfer for both signs, probes both signs of the mean attenuation obstruction, and integrates the linearized currents on a log mesh independently of the beta integral formula. These tests concern identities and scales. The proof uses the continuum estimates and does not infer compactness from a finite grid.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
