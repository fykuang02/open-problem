# PC-1862 verification record

Read the official question and the cited amorphous-flow review, local-yield geometry paper and pressure-control result. Checked project status, the current contribution list and all-state issue search. The PC-380 results were unrelated to this question. I searched for stationary force inference and image-based shear diagnostics.

A single power-balance formula loses its denominator at equilibrium. I added the derivative of the shear stress as a second test and checked that the entropy identity forces at least one signal at every rate when the drive changes the energy. For one spatial sample I separated the general covariance requirement from the exact Gaussian example. The example uses a disordered harmonic network and cannot test plastic rearrangements.

Run `python -I -B -X utf8 check.py` with NumPy and SymPy. The interaction curvature and mode covariances passed, and the measured risks at rates -2, 0 and 1 were 0.956520, 0.773363 and 0.816308 over 50000 independent synthetic images per rate. See [output](check_output.txt). No supplied project checker.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
