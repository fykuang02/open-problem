# PC-13164 research record

I checked the three low-index orientations in [the simulations](https://arxiv.org/abs/0905.4569) and used the six rotations in the [sphere spectral-gap result](https://doi.org/10.1002/cpa.3160400402). Conjugacy under cube rotations lets a single integrated comparison see the whole gap. A fixed Lipschitz estimate alone loses a power in the cap argument. Bounding the transverse supporting coordinate in terms of the unknown oscillation restores the cubic bound. I chose an orbit with no coincident rotated directions and verified that feature by exact arithmetic. The missing step concerns near-critical Ising pressures for rotated interfaces. The example addresses the information in three directions, without disputing the numerical trend.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
