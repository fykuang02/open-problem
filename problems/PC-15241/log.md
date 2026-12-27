# PC-15241 research record

2026-12-27. Read the question and literature linked in the proof. Checked contributions and the all-state issue search without finding a same-number submission. An ordinary energy-window average changes the sampling measure of eigenstates. I used strict interlacing to isolate the at most three branches and tested how close a pole can come to their midpoints. Half-width regularization preserves all the logarithmic exponents up to constants.

Ran `python -I -B -X utf8 check.py` with NumPy and SciPy on the periodic cube of side three at target zero. The nearest rank changed from 15 to 14. Integrating over the potential and over the two branch images agreed within 1e-9 for orders 1, 1.25, 2 and 3. This checks the reduction, with no extrapolation to criticality or assertion about the value of critical disorder. The problem has expert review. This log omits the full trajectory.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
