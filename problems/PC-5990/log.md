# PC-5990 verification record

Checked the problem page, contribution and status snapshots, all-state issue search and the force-monopole preprint's stabilized-sector discussion and sparse question. No same-number submission found. I searched for work on the sparse oscillator model and the weak-coupling density of states.

The inverse derivative term prevents a direct lower bound on the monopole stiffness from a local principal minor. I instead counted edges with large diagonally normalized coupling and bounded the correction from overlaps. A second step used stationarity out to two stiff shells to control the shift and diagonal Hessian at a selected soft endpoint. I checked that the exceptional-vertex estimate bounds the number discarded separately at each minimum, without assuming simultaneous pointwise bounds there.

Run `python -I -B -X utf8 check.py` with NumPy and SciPy. The single-edge expected count divided by its leading term changed from 1.17986927 to 1.05995642 as s decreased from 0.01 to 0.000001. The three stationary dimer Hessians passed the direct inverse check. See [output](check_output.txt). There is no official checking program.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
