# PC-8432 · Local research record

The official card asks about the centered second moment, with fixed parameters in an infinite chain. The nearest previous maximum bound treats atomic-limit harmonic terms. A normal form in finite localized mode boxes was chosen to allow arbitrary fixed nonzero hopping. I checked the exact transfer-product hypothesis in Bucaj et al. against the rescaled uniform potential and used only their fixed-vector large deviation estimate. The withdrawn 2008.10171 preprint was excluded from the argument.

Three checks changed the construction. First, individual level spacings cannot control quartic combinations. The conditional polynomial argument tests a net of deterministic initial values and energies before the random eigenvalues are inserted. Second, errors in an approximately conserved mass can dominate small leaks. The proof squares truncated transformed amplitudes and retains the higher-degree terms so that the mass is exactly nonnegative. Third, one cold cut can control passage but cannot preserve a local peak under time reversal. Two independent boxes bracketing a maximizing site give a positive observable with cancelling fluxes at both ends.

The test computes a selected coefficient of the block recurrence by exact finite differences in the first potential and independently uses the Chebyshev polynomial recurrence. It checks Hellmann–Feynman sensitivities and the sextic order of dressed action drift for a sample box by direct differentiation of the site dynamics. These checks are independent of the large-time and probability estimates. The observation of transient hot sites does not force ballistic motion, confinement, or any particular tail exponent.

The source list and the commands are linked from the main note. The public same-question search in the batch records returned no matching discussion.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
