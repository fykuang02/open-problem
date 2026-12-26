# PC-8633 research record

2026-12-26. I checked [the statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-008633/), [CMP (3.7), Remarks 5–6 and Section 4.2](https://arxiv.org/pdf/1305.4410#page=14) and [JOP Theorems 1.1 and 1.2](https://web.ma.utexas.edu/mp_arc/c/07/07-1.pdf#page=3). The incoming-state representation, the scattering estimates and the partitioned Green–Kubo theorem belong to those works. I found no prior same-number submission in the supplied issue search.

Differentiating the biased propagation directly risks a time factor that spoils integrability. Subtracting the exact biased equilibrium current keeps the propagation unchanged. I checked uniformity at colliding thresholds, then separated fixed-order continuity from the large-order estimate. The checks use a finite interacting loop and two independent quasi-free calculations. No finite reservoir is used as a substitute for the steady-state limit. The proof works strictly within the small-coupling scattering threshold.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
