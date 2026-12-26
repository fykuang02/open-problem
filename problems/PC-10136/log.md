# PC-10136 | Local research record

- Used the founding statement in the local Physics Commons snapshot. The observable is the squared commutator with the two thermal half weights retained. Fixed-height levels were essential in selecting the construction.
- Reviewed the original front, thermal, free-edge, trace, XYZ and locality sources linked in the manuscript. The standalone XYZ result concerns finite-support charges and cannot imply chaos of the composite chain.
- Derived the nearest-neighbor signs by acting on the two spin bits. Rechecked ordering of the two determinant words with a six-mode Fock-space trace, including the complementary parity convention. Direct result 0.5314011653.
- Checked that the cut defects in the thermal trace survive the large-time limit even though their normalized action on the overlap goes to zero. Replacing the Fermi function by a scalar at the start would lose the prefactor.
- Tested both regulated one-body determinants on open chains of length 8t+40. From t=8 to t=64 the diagonal term approaches the two-cut value 0.4443474257 within 0.00076. The displayed ratio is Re(T-U)/d^2. It varies nonmonotonically and does not yet match the limiting deficit precisely. Extra exploratory runs at t=128 and 256 give 0.100595 and 0.100234. The short reproducibility script bounds only the error of the diagonal term in this test.
- Numerical comparison at beta 1.7 and mu 0.55 uses the reduced determinant deficit at the edge. At t=4096 the mismatch is about 0.000150. Adding t=13824 reduces it to about 0.0000665. The limiting quadrature gives 0.0961616501. These are numerical tests with a scaled cutoff 14, not rigorous quadrature errors or simulations of the full spin chain.
- Scope check. Only the projected edge tail after scaling is evaluated. The model has a hidden free sector. Neither an arbitrary nonintegrable chain nor a fixed-ray large deviation follows.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
