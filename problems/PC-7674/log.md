# PC-7674 | Local research record

- Read the stored founding statement and the local copy of the discussion of issue 7619. The missing odd-cell parameter is fixed here at +0.65 from the original article. Negative or radius-growing deformations are outside the stated result.
- Reviewed the source articles linked in the manuscript, including prior transfer-matrix work. The new calculation focuses on the scaled interval, the three related half-block discretizations and the distinction between a thermodynamic envelope and a first local maximum.
- Rechecked the factor of two in the logarithmic integral using evenness of the amplitude. The integral controls bad-time measure but cannot forbid isolated zeros.
- Derived the history transfer product with endpoint amplitudes, including the no-flip occupied history where both factors use the same label. The finite-radius and continuum spaces use the same ordered event times.
- An initial one-cell argument failed at pi/sqrt(2). Computed the two-cell moments by rational integration over label ranks to remove that exception. The Taylor bound uses only the star norms. The exact inequalities in check.py are the reproducible certificate.
- Independently generated the finite constrained spin basis from circular spacings. At a=16 and M=2, the three amplitudes at scaled time 2.22144 are 0.0337773, 0.0365529, 0.0440984. The continuum value is about 0.0371402. The direct variances agree with the deletion-plus-creation calculation for all tested chains. Grid maxima check only the chosen scale. Some small cases attain the endpoint of the test interval.
- Scope review. A thermodynamic liminf and a bound after changing size do not determine the original moving peak. The two-eigenvalue differential criterion is conditional. The global leading spectrum, first-peak placement, all-radius constant and scar tower remain open.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
