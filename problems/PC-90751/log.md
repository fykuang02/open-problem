# PC-90751 · Local research and verification record

2026-12-26. I took the wall, signs, factors of 1/2 and weak-limit question from the archived founding statement. The matching public discussion was the original problem #5784. I compared the Collura–De Luca–Viti prediction with Stéphan's lattice formulas, the free-chain counting calculation, the recent ground-state emptiness work and the spin-helix literature linked in the note. The wall count differs from the fidelity event studied in PC-14085.

I used the variational maximum of the current minus the moving-frame density as a starting bound. A free sea saturates that bound. I checked that the double commutator has a strict sign in every interior sea by two-particle momentum scattering. I then checked the low-energy error estimate for states without a Gaussian ansatz, the cost of entering and leaving the moving ramp, and the cost of shifting a noncommuting exponential dressing. A bound on each exponential separately at every shift would have lost the leading coefficient. The interpolated endpoint estimate avoids that loss.

I ran `python -B -I -X utf8 check.py` with single-thread NumPy and recorded its stdout in `check_output.txt`. The two-particle sum agrees with finite-volume Wick minors to 1e-11 on 12 ring/velocity pairs. At the origin the analytic commutator density is approximately 0.18782297. Independent spin matrices verify the continuity sign, diagonal interaction difference and exponential generator to first order for both signs of the interaction.

An initial seven-site test incorrectly allowed the local correction to touch the open endpoint. The helix carries a boundary term there. I retained this as a negative control, with expectations of opposite signs and magnitude 0.025338. Moving the full support of the correction into the interior restores zero expectation to 1e-13. The proof employs the interior commutator and keeps the initial and final ramp costs explicitly.

There is no fitted current, large-deviation rate or conjectural rational/irrational extrapolation. The bound is strict relative to the free profile. Neither convergence nor equality with the target profile follows.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
