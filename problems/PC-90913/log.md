# PC-90913 research log

Read the Langevin equations, parameter conversion and switching experiment of Fialko and Lakhno. A direct energy stopping argument pays for all N lattice degrees of freedom. Subtracting their independent thermal response exposes a multiplicative electronic perturbation. A single deterministic corrector still costs the square of the maximum bath coordinate and introduces a logarithmic loss. A second corrector has a dimension-independent velocity trace because both the coupling and the derivative of the electronic current are Hilbert–Schmidt with bounded norms.

I checked the effect of quotienting out phase, the coercivity of the constrained minimum by an independent two-site comparison and the oscillator velocity normalization. The script solves the two Poisson identities for the quadratic tangent dynamics and tests the cold dissipation residual. This is an algebra check rather than an extrapolation in system size. The remaining issue is to determine the growth beyond the guaranteed survival scale.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
