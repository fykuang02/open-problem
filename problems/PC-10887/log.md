# PC-10887 research record

The [official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010887/) calls for expert review. The all-state same-number issue search returned no matches. The [2026 paper on singular initial data](https://arxiv.org/pdf/2610.31570) discusses the large-data obstruction and gives a conservation argument in its stronger local solution class. I also checked the scope of [Cercignani's work on weak solutions](https://www.sciencedirect.com/science/article/pii/089396599500011E), which discusses a one-space-variable estimate. The [present argument](README.md) gives a sufficient condition directly on three-dimensional renormalized solutions.

Absolute velocity-weighted collision integrability is costly for unequal incident speeds. Capping the energy and taking the angular average before discarding the positive part makes the loss quadratic in the smaller squared speed. Dyadic resummation then allows a supremum of the shell masses in place of a full moment of order three halves in the mixed norm. The argument requires the global energy inequality to control the opposite sign. It does not construct solutions satisfying the additional assumptions.

Run `python -I -B -X utf8 check.py` with the standard library. The [script](check.py) integrates the piecewise-linear cap exactly over rational post-collision intervals. The [output](check_output.txt) records 17,600 angular cases attaining a maximum normalized loss of one, and 181,230 checks of the exponents including the offset shell. No endpoint estimate for a PDE solution is inferred from those tests. This record does not include a full session transcript.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
