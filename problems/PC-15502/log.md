# PC-15502 research record

I surveyed a finite-repulsion rotating-frame band to locate a trial separated from the uniform and 120-degree energies. A comparison at fixed density could miss coexistence, so I tested a common grand-energy line with unequal domain densities. The endpoint argument allows arbitrary Slater occupations in the planar rotating frame and splits off weak moments before estimating the split bands. The trial uses a specified set of cells and needs no self-consistency assumption.

A preliminary rounding of the odd sine combination broke inversion pairing in the last digit. I changed to a common integer numerator before squaring and verified inversion on every cell. The certificate now uses rational bounds including clipping cusps and midpoint errors. The resulting interval is a sufficient variational interval only. The argument supplies no lower bound for the energy of correlated endpoint phases.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
