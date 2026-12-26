# PC-90764 · Local research record

I checked the product-law convention and the precise Lebesgue normalization against the question, then read Lukkarinen and Spohn's regularization prescription and the different initial-data and time assumptions of Vassilev and Wu. The contribution here is a joint limit for the current **loss** at equilibrium. A fixed-order perturbative coefficient alone would not justify it.

I first formed the harmonic part of the current. Its derivative is an antisymmetric quartic force. The Fourier multiplier of the force kills any opposite pair, even under the harmonic flow. I checked the derivative both by telescoping and by direct finite-ring multiplication of the difference matrices. In the insertion estimate, a single contracted leg can erase the position of the derivative. Estimating that trace by the size of the tensor is unsafe. The proof instead removes the complete trace first and bounds only coincidences where the position remains fixed. The cubic and fourth-order single-variable corrections were checked separately. Centering eliminates an unrestricted scalar.

For the collision limit I compared two kernels on monotone pieces. A naive division by the phase gradient fails near the acoustic edge. Subtracting a bounded multiple of the phase gives a numerator controlled by the velocity spread. The comparison works for all sign patterns. The final kernel theorem is used on a periodic Lipschitz function, avoiding an assumption of continuity for the group velocity.

The numerical test is independent of the perturbation estimate. It compares a direct block matrix exponential and all Wick pairings against a one-dimensional Fourier transform, then integrates the triangular covariance at two ring sizes and evaluates the shell by a different angular parametrization. I reran both harmonics with larger rings to check that the transient at time 1024 is distinct from a periodic wraparound effect. The second harmonic retains a visible finite-time correction. The printed extrapolation carries no rigorous error bar. These checks do not simulate kinetic times or establish a nonzero kinetic interval.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
