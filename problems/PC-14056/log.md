# PC-14056 research record

2026-12-26. I checked [the problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014056/), the original [two-region comparison](https://doi.org/10.1103/PhysRevLett.64.475), [the leading-order work of Goel](https://hexagonmath.org/pdf/2612.07704v1), and the distinct [single-spin instability](https://arxiv.org/abs/2611.26304). The supplied search contained no earlier same-number submission. I treat the leading density balance as prior work and do not rely on the claimed optimality of a macroscopic mixture.

To go beyond the leading scale I kept the exact spinless band and estimated the half-filled canonical energy in both directions with a volume-uniform remainder. A crude unrestricted two-spin kinetic bound would charge each minority spin an energy of order one. Using the hole boundary charge before applying interlacing improves this to a constant times the hole Fermi energy above the band edge plus an inverse-repulsion term. The checks compare the induced Laplacian and boundary potential, the strong-coupling coefficient on a plaquette and the tangent expansion against direct band integrals. The variational curve only gives a necessary condition for saturation.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
