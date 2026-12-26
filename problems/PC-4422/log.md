# PC-4422 · Calculation record

The direct fusion-path calculation uses Eq. (127) of [Constrained integrability and anyonic chains](https://arxiv.org/pdf/2605.28946) literally. The rank-one projector is diagonal in the difference on one sublattice and in the Fourier basis on the other. Relabeling two projectors to produce a reflection-symmetric interaction is not a harmless convention change. The exact triangle test arose from trying to verify the proposed integrability before invoking continuum results. It tests even a period-two correction, and makes no inference from nonintegrability to the absence of conformal invariance.

The spectral question is separate. [Finch, Flohr and Frahm](https://arxiv.org/pdf/1710.09620) discuss the difference between central charges and conformal spectra. I tested the standard untwisted charge pairs, which do not require knowing a velocity. I compared the direct path Hamiltonian to all charge blocks for three clocks and compared unprojected charge energies to momentum resolution for five clocks. At ten clocks all five zero-momentum energies were tested independently. The large MPS runs use the measured energy on a normalized state. The discarded weight for a 48-state exploratory run exceeded TeNPy's default threshold. I moved to 64 states and recorded the maximum discarded weight in each final sweep. The convergence study used 96 states for selected sectors and a different seed with 72 states. The smallest splittings are not robust to all such errors. I have retained the caveat on seed dependence.

A character phase reversal reverses the charge labels and leaves the sorted energies unchanged. The two path components are translation partners and should not be counted as parafermion conjugate partners. Public search matches for other problem numbers were unrelated. The discrepancy does not determine how the numerical figure in the original paper was generated.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
