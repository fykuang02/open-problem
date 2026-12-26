# PC-13159 research record

I checked the original conjecture on p. 23 of arXiv:cond-mat/0607747 and the winding convention of arXiv:2207.03301 on 26 December 2026. The fixed-size RK trace weights each connected component once. Counting each winding only once would miss an exponential family of frozen states. I used Ch. 6 of arXiv:1601.06354 to separate them. The temperature-first argument needs no size-uniform perturbation theory. For the simultaneous limit I instead bounded quantum entropy through local RK kernels and used the square-dimer probabilities from arXiv:math/0008220 and math-ph/0311005. The determinant cross term has a plus sign. The resulting bound reaches one quarter only at zero slope in the infinite Gibbs law. Finite-volume component means can exceed one quarter, as the enumeration confirms. The long-distance stiffness question survives both limits.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
