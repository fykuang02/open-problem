"""Rational checks of lag and cell exponents. No simulated dynamics."""
from fractions import Fraction as F


def cubic(x):
    return 10*x**3 - 29*x**2 + 33*x - 12


lo, hi = map(F, ('0.6571131117788859', '0.6571131117788860'))
assert cubic(lo) < 0 < cubic(hi)
for h in (lo, hi):
    z = 1/h
    delta = (6-9*h)/(h-F(1, 2))
    ell = 2*z+2*h-3
    assert abs(ell-(6-8*h)/delta) < F(1, 10**12)
    assert abs((5*h-3)/delta - (z-1)) < F(1, 10**12)
    assert 1 < ell < z < 1/delta
    assert (2*h-1)*z - 2 == -z
    assert (ell-1)*(2*h-1) == (z-ell)*(2-2*h)
    assert F("0.112443") < (ell-1)*(2*h-1) < F("0.112444")
    for m in range(1, 100):
        alpha = 1 + (ell-1)*m/100
        a = 1 + (alpha-1)/(2*h)
        b = 1 + (alpha-1)/(2*(1-h))
        assert 1 < a < b < z
        assert 2*h*a-2-(alpha-1) == 2*h-2
        assert 2*alpha-2*(1-h)*b-2-(alpha-1) == 2*h-2
        assert alpha + ell - (alpha-1)-2*z == 2*h-2
        for u in (alpha, ell, (ell+z)/2, z):
            bound = min(0, u-ell) + 2*h*u-2 - 2*(u-z)
            assert bound == min((u-1)*(2*h-1), (z-u)*(2-2*h))
print(f"ell={float(ell):.10f}  z={float(z):.10f}")
print(f"largest loss exponent={float((ell-1)*(2*h-1)):.10f}")
print("Slope, spatial averaging, cell count and both frequency tails passed.")
