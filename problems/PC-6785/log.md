# PC-6785 research record

2026-12-27. I checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006785/), [thermal connection paper](https://arxiv.org/pdf/2610.22284) and [one-dimensional representation theorem](https://arxiv.org/pdf/2508.07784). The same-number search supplied for this review returned no earlier contribution.

I compared a compactly supported test in the one-electron Gibbs sector with the exponential moment from the two-electron eigenvalue equation. I selected the particle number by scaling the trap so that the Coulomb cost lies strictly inside the free gap. This avoids relying on a vacuum or one-electron endpoint. The conclusion excludes an explicit range of confining forms. It leaves general thermal representability with unrestricted growth unresolved.

The [test](check.py) uses NumPy to diagonalize a finite grand ensemble, isolates the spin multiplicity in the sector estimate and checks the powers with rational arithmetic. See [output](check_output.txt) and [derivation](README.md).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
