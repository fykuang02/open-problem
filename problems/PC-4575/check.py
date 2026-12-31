"""Check half-integer formulas and the repeated-frequency cancellation exactly."""
from fractions import Fraction as F

def H(n):
    return sum(F(2, 2*j+1) for j in range(n))

for m in (1, 2, 4, 7):
    P = {F(2*j+1, 2) for j in range(-m, m)}
    for t in range(1, 2*m+3):
        cse = 4*m-2*sum((2*p+t)**2/(4*p*(p+t)) for p in P if p+t in P)
        assert cse == (2*t+t*(H(m)-H(abs(m-t))) if t <= 2*m else 4*m)
        coe = min(t, 2*m)+sum(p/(p+t) for p in P if p+t not in P)
        assert coe == 2*min(t, 2*m)-t*(H(m+t)-H(max(m, t-m)))
        for s in range(1, t):
            for p in P:
                a = sum(p+j for j in (-t, t) if p+j in P)
                b = sum(p+j for j in (-s, s) if p+j in P)
                assert a*b == sum((p+j)*(p+k) for j in (-t, t) for k in (-s, s)
                                  if p+j in P and p+k in P)
                if abs(p) < abs(m-t):
                    assert a in (0, 2*p)
    print("M", m, "verified through t =", 2*m+2)

from math import comb
for ell in range(401):
    w = F(comb(ell, ell//2)**2, 4**ell) if ell % 2 == 0 else F(0)
    assert w <= F(1, ell//2+1)
    assert 4*ell*(ell+1)*w <= 12*ell*(1-w)
print("Spin projection inequality verified for 0 <= ell <= 400")
