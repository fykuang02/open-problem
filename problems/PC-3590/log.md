# PC-3590 research log

2026-12-26. Read the 36-site count and energies in cond-mat/9802168 and the triplet benchmark in arXiv:0801.2735. Compared the projected basis calculation with cond-mat/0003080 and the dressed-space motivation in arXiv:2004.01107. The existing 36-site projected spectrum makes an energy comparison alone insufficient. Used a quadratic spectral majorant to test the entire exact low subspace against the undressed dimer span. The 48-site selection test uses the two inversion-odd sectors of Table I in arXiv:1611.06990. No matching public submission appeared in the issue search.

Recomputed overlaps and Hamiltonian elements by oriented transition loops. Evaluated the full second moment by permuting spin labels across the 18 bonds on empty triangles. Verified Hermiticity with integer coefficients and checked the symmetry dimensions including momentum stars. The projected ground energy agrees with the earlier short-range result. The 68th and 69th projected gaps straddle the physical gap.

Used floating-point Cholesky only to propose rational factors, then checked the residual row inequalities using integer arithmetic. Ran python -B -I -X utf8 check.py with one thread. The numerical level table and the external spectroscopic threshold are separate from this certificate. No size extrapolation was attempted.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
