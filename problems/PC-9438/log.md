# Local research record for PC-9438

26 December 2026. Source statement in batch21/commons_founding.json. The key quantifier is a single decay rate for all positive resolvent powers. I checked [Riddell et al.](https://arxiv.org/pdf/2402.19096) for the deformation, perturbative estimates and finite strips, and [Bertini, Kos and Prosen](https://arxiv.org/pdf/2012.12254) for the undeformed peripheral classification.

I first separated fixed-strip decay from uniform-in-order decay. The missing implication from estimates near the resolvent point to estimates for individual words uses positivity of uncentered strips and harmonic measure. A direct clean-law example would violate the disorder hypothesis. Interpolation over an open set of smooth positive laws gives a contradiction using only clean finite polynomials. The deterministic test strip has a coherent longitudinal cycle with two imperfect reflections. Its exact rate approaches one, while a Clifford estimate removes temporal twists at a width-independent cost.

The independent time-direction contraction uses explicit Kraus matrices including both boundary qubits. The spatial contraction uses reshuffled gates and a periodic wire permutation. The test also acts on every claimed longitudinal basis element, including the two-site cycle, and checks the twist inequality on small widths. Command and coverage are recorded in README.md and check_output.txt. These diagnostics do not test the infinite-dimensional category argument numerically. The proof is existential in the disorder law. It cannot be used to label a given experimental ensemble or to decide the structural stability of spectral statistics.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
