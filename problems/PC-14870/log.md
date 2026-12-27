# PC-14870 research record

2026-12-27. Checked the question, accepted contributions and all-state issue search. No earlier same-number submission appeared. The references in the proof explain the distinction between regular entry laws and Bernoulli signs.

A two-site density bound for continuous variables cannot be used on the sign distribution. I retained just one candidate per independent block and kept the full residual, including the rows in the boundary strip. Its disjoint support gives the deterministic count inequality. Matching one-sided void information then fills the available mean count, so no comparison of all individual eigenvectors is required.

Ran `python -I -B -X utf8 check.py` with NumPy. The periodic matrix had 180 sites and bandwidth three. All 21 span and counting checks on six block vectors passed. These vectors test the deterministic inequality only. There is no supplied checker. The full trajectory is not included.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
