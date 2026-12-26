# PC-90856 research log

2026-12-26. Reviewed the [listed definition](https://openrsi.foundation/openrsi-physics/commons/p/PC-090856/), the numerical studies in cond-mat/0609717 and cond-mat/0004092, the conductivity-measure framework of arXiv:1703.02276 and the even-fermion propagation estimate in arXiv:1705.08553. The same-number search returned the original problem.

The main obstacle to a density test is the stiffness term at zero momentum. Used the exact gradient identity at every other longitudinal mesh point, then a short-range truncation of the response as a function of that momentum. Interpolating from the bounded nonzero samples using Bernstein's derivative estimate improves the time dependence over a direct absolute sum. Averaging displacement in time keeps a strictly positive comparison kernel at all frequencies.

Ran python -B -I -X utf8 check.py. The exact-sector calculation includes random site energies, both spin species and repulsion. It checks the continuity identity and evaluates the density-displacement integral independently of the current representation. No thermodynamic phase is inferred from this example.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
