# PC-90773 research record

A local half-odd-integer twist produces an inexpensive state but need not give a large excited singlet component. Used a time-reversed reflected partner and spin reflection positivity to bound the paired projection below. A smooth charge inequality bounds the total-spin variance of a single twisted state. Applying the imaginary-time rotation to intervals of fixed size ratio, instead of a pointwise correlation as in PC-14055, removes all nonscalar contributions to the paired vacuum overlap up to a controlled error. The transfer proof uses independent time lists for all bonds.

The numerical test uses the zero magnetization sector. For vectors in that sector the y-rotation overlap is a polynomial in the cosine of degree at most total spin. Its normalized integral selects the singlet weight. Reflection positivity is checked angle by angle at quadrature nodes. These small intervals are used only to check the algebra, not to bound the unknown limiting quotient.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
