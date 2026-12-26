# PC-3634 research log

2026-12-26. Read the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003634/) and the conventions of [Osborne et al.](https://arxiv.org/pdf/2403.08858) for the charge-proliferated quench and the three observables. No same-number solution appeared in the issue search. Set the field components equal and positive and chose uniform up vertical flux. This study uses the spin-half electric polarization. The earlier spin-one sector leakage calculation for PC-1376 concerns a different process.

The first resonant condition came from the allowed single-hop costs. Compared circumferences four and six at length two, then added length three at circumference four. Explicitly checked a later window because a small fidelity at the condensate peak could reflect a delay. This produced a large axial-length dependence at resonance. The shared cylinder enumeration is also used in PC-3635, where the initial state is instead an interacting finite-mass ground vector.

For a large field, fixed-polarization degeneracy requires care. The column sum of Gauss's law and the saturated vertical links imply uniqueness under the additional maximal-mass condition. Used block elimination to get an all-time spectral-weight bound. Ran python -B -I -X utf8 check.py. The tests are finite-volume diagnostics and cannot locate a bulk threshold.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
