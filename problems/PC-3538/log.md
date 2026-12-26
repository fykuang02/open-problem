# PC-3538 research record

Compared Read's disorder-averaged argument with issue #7638 and checked that the revised problem contains the required diameter moment. Instead of replacing absolute couplings by variances pointwise, I used a deterministic upper secant of an averaged log partition function and concentrated it over the cut. I checked the role of coupling covariance, the order of normalization and averaging, the conditional product tail argument and clipping at both ends of the allowed mean range. The finite channel check includes nonuniform exterior mixing and asymmetric coupling distributions. There is no proof here of square-root fluctuations for an intermediate area-order mean.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
