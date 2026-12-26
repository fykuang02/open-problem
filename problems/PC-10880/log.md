# PC-10880 research record

The annealed interaction is exactly the integral over a decorated ferromagnetic edge. I compared the second disorder moment to this model, retaining the cross term between the two replicas. Rotating the decorated edge absorbs that term before integration. A scalar estimate taking its absolute value separately at each edge would lose a power of the disorder parameter.

I checked the mixed derivative numerically and tested the translated kernel beyond physical spin differences. The plaquette control uses the normalized SU(2) edge density with dimension-j Fourier eigenvalue I_j(2r)/I_1(2r), obtained by integrating the sine character against the Haar angle density. Four edges raise each eigenvalue to its fourth power. The check integrates the resulting partition function and its square against the analogous disorder holonomy density at two truncation orders. This is a normalization and scaling check on one loop. It gives no infinite-volume conclusion.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
