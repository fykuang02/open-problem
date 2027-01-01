# Research record for PC-90789

Read the patch estimates and Fourier argument of #6850 and #13304. Uniform recurrence of a vector of phases costs exponentially many steps. Measuring one scalar displacement instead gives a threshold reached along any path to a large translation. A cyclic step function tests the resulting inverse-tail dependence.

Executed `python -I -B check.py`. The check verifies the exponent tradeoff by fractions and tests both cases of the projection estimate numerically on sampled six-valued words and an exact half-cycle step pattern.

~~~text
100 rational choices of eta verified
half-cycle residual rounded 0.05040161
constant, step and 20 seeded six-valued words verified
~~~

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 01:31:10 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
