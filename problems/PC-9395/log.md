# PC-9395 · Research and verification

I compared the real-space Fourier problem with the classical cubic dipole literature and kept the synthetic bond variables of the original model. The exchange sign, sample prescription and order of the pair sum all matter. In particular a conventional parity alternation in all three directions has zero exchange eigenvalue for the cubic prescription. Simply substituting an effective coordination number in a two-sublattice calculation misses the leading instability.

The layer and column reorganizations check opposite extrema. They are evaluated separately to avoid sensitivity to the order of a conditionally convergent summation. In the synthetic direction the linearized instability led to a candidate global inequality. A separate reading checked its cubic term and absorption estimate, and simplified the bound on the trigonometric constants. The threshold is exact only for the indicated product minimization. The quantum estimate uses an operator identity, the variational principle and the entropy bound, not the product-state coherence inequality for a correlated state. The final small test intentionally uses entangled amplitudes.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
