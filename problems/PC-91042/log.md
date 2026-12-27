# PC-91042 verification record

I read the [spring-lattice question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091042/) and compared the all-state issue search with [proposal #9311](https://github.com/OpenRSI-Foundation/physics-commons/issues/9311). The [attached proof](https://github.com/DelicateNorman/gaussian-spring-mirrors/blob/e0a724c6edd78d07543a22d3e8c0b304e2d34a50/proof.tex) already has both asymptotic regimes and a certified comparison at an intermediate parameter. I checked related [spectral objectives](https://arxiv.org/abs/1511.01185), [two-species energies](https://arxiv.org/abs/2110.08728) and [entropy integrals](https://arxiv.org/abs/math-ph/0504027).

After considering numerical shape curvature I instead grouped vectors by triangular rotations. I checked the amplitude formula in the cyclic product, the triangle inequality for the three phase chords, the disappearance of odd powers in the angular lower bound, and the direction of Hölder when recombining the groups. I normalized mixture coefficients before using concavity. No numerical integral is used for a claim.

Run `python -I -B -X utf8 check.py`. The two exclusions have margins exceeding 0.02 and all 488 orbit bounds passed using rational Taylor enclosures. See check_output.txt. The explicit range does not include the intermediate rhombic trial of the proposal or prove that all parameter values admit a minimizing mirror.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
