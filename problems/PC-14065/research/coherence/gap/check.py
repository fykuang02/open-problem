"""Rational checks on the exponents and on the finite time filter."""
from fractions import Fraction as F
from collections import Counter


def cubic(h):
    return 10*h**3-29*h**2+33*h-12


lo, hi = F("0.6571131117788859"), F("0.6571131117788860")
assert cubic(lo) < 0 < cubic(hi)
for h in (lo, hi):
    ell = 2/h + 2*h - 3
    cap = 1 - h + (1-ell)/2
    k = F(".15")
    b = F(2, 3)
    eta = F(".001")
    assert 1 - 1/h == h - 1 + (1-ell)/2
    assert 0 < k < cap and 1 + k < ell
    assert 0 < eta < min(k*b, k*(1-h), k*(2-2*h-b))
    assert 2*(h-1) + k < 1 - 1/h
    assert 1 + k*b == F("1.1")
    assert 2*(h-1) - k - (2*(h-1)+2*k*(h-1)) == -k*(2*h-1)
    assert F(".04713393") < k*(2*h-1) < F(".04713394")
print(f"ell={float(ell):.10f}  kappa cap={float(cap):.10f}")
print(f"kappa=.15  b=2/3  eta=.001  fraction exponent={-float(k*(2*h-1)):.10f}")
for m in (2, 3, 7, 19):
    weights = Counter(a-b for a in range(m) for b in range(m))
    assert sum(weights.values()) == m*m
    assert all(weights[n] == m-abs(n) for n in range(-m,m+1))
    derivative = {n: weights[n-1]-weights[n] for n in range(1-m,m+1)}
    assert all(v == (1 if n > 0 else -1) for n,v in derivative.items())
print("Triangular weights and telescoping differences checked at four lengths.")
