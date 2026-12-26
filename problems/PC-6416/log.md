# PC-6416 research record

I checked the algorithm and observable conventions against arXiv:cond-mat/0004231 and cond-mat/9801079 on 26 December 2026. An initial quotient by all translations missed the leading eigenvalue at side four. Keeping checkerboard parity and testing a cubic staggered count recovered it. The full inertia computation then separated that mode from the rest of the spectrum. The side-six certificate uses the variational direction only. Independent row counts check orbit coverage and the normalizations. Short-size trends are insufficient to infer a dynamic exponent.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
