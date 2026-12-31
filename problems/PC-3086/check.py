"""Finite, non-asymptotic tests of the scalar cone ingredients."""
from math import acosh, asin, exp, pi, sinh, cosh, factorial, sqrt

for j in range(101):
    s = j/100
    assert asin(s) <= pi*s/2 + 1e-14
for t in (2, 5, 10, 20):
    x = 3*t
    a = acosh(x/(2*t))
    assert abs(x/t-2*cosh(a)) < 1e-13
    bound = exp(-a*x+2*t*sinh(a))
    # Exact rational summation of the Bessel series followed by conversion.
    from fractions import Fraction
    value = sum(Fraction((-1)**j*t**(2*j+x), factorial(j)*factorial(x+j))
                for j in range(140))
    assert 0 < float(value) < bound
    print(t, x, "Bessel / steepest descent", format(float(value)*sqrt(4*pi*t*sinh(a))/bound, ".9f"))
