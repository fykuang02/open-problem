# PC-3635 research log

2026-12-26. Compared the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003635/) with the finite-mass protocol in [Osborne et al., supplemental Fig. S3](https://arxiv.org/pdf/2403.08858). No same-number previous solution was found in the issue search. The goal was to distinguish two simultaneous changes in that protocol.

A preliminary lowest-eigenpair calculation returned an arbitrary vector in a degenerate zero-transverse-hopping space. Replaced it with a row-by-row minimization and tested the competitors by integer principal minors. In particular the three-column free-chain ground space uses a nonuniform central vertical mask. Compared a coherent preparation and a pinned one. The full-sector graph and Gauss-law enumeration use the same boundary convention as the field-bias study, PC-3634. The preparation, dynamics controls and observables of interest here are different.

Ran python -B -I -X utf8 check.py with a fixed starting vector seed. Checked the variance identity using the actual final Hamiltonian and the difference Hamiltonian separately. Investigated the order of parameter replacement rather than reading causality from the matched sweep alone. The short-cylinder signal depends on the chosen branch and the observation window.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
