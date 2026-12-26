# PC-90923 research log

2026-12-26. Read the rotated-basis tuning and order of limits in the question and checked the perturbative context of Si and Kotliar. The finite-temperature argument has to maximize free energy. A finite oscillator displacement alone does not control the infrared limit. Used an interpolation in counterterm weight with a periodized covariance and a temperature-uniform log-frequency approximation.

To avoid losing curvature at zero temperature, changed the independent variable to the target populations on a fixed interior ball. Verified the spectral response bound by a finite difference in one truncated bath and checked exactly the doublet optimum at zero bath strength. Ran python -B -I -X utf8 check.py. See check_output.txt. These calculations test equilibrium tuning only. The dynamical criterion and its critical coupling require separate work. No earlier same-number solution was located in the checked sources.

Checked the two-dimensional endpoint ground space once more and added the first-order in temperature splitting. At inverse temperature 1024 the scaled first-level shift is 0.3828394, against a limiting value of 0.3831192.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
