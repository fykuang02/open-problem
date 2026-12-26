# PC-7399 research record

2026-12-27. Read the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007399/), the [roadmap discussion of disorder](https://escholarship.org/content/qt3tp1q95s/qt3tp1q95s.pdf) and the [cold active motion paper](https://link.aps.org/accepted/10.1103/PhysRevLett.120.238101). No prior same-question submission was identified.

The force-free classification motivated a sign comparison with a shared torque field. A radial barrier hides torque until irreversible entry for one sign and makes it inaccessible from outside for the other. I used a Poisson void between the previously revealed region and the new capture point to account for the dependence introduced by deleting close centers. A separate ring construction permits small forces by changing the support radius.

A divergence-free perturbation of a constant vector gives two invariant heading graphs for the additional weak-force position-only escape example. The common torque is computed before adding a potential in the region where both graphs are constant.

Ran `python -B -I -X utf8 check.py`. Finite tests verify the local stability, convergence and heading-graph calculations. Almost-sure outcomes use the geometry and fresh-region argument, with no statistical extrapolation.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
