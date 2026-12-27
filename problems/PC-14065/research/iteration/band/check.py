"""Check exponent identities and example bounds without any dynamics simulation."""
from fractions import Fraction as F


def cubic(x):
    return 10*x**3 - 29*x*x + 33*x - 12


def scales(nu):
    q = nu - F(1, 2)
    lam = 6 - 8*nu
    d = (lam - nu)/q
    e = (5*nu - 3)*nu/(1 - nu)
    assert (e - d)*q*(1 - nu) == cubic(nu)/2
    return q, lam, d, e


lo, hi = F("0.6571131117788859"), F("0.6571131117788860")
assert cubic(lo) < 0 < cubic(hi)
for h in (lo, hi):
    q, lam, d, e = scales(h)
    z = 1/h
    ell = lam/d
    assert 1 < ell < z
    assert abs((5*h-3)/d - (z-1)) < F(1, 10**11)
    assert abs(ell - (2*z+2*h-3)) < F(1, 10**11)
    assert abs(1 + (ell-1)/(2*(1-h)) - z) < F(1, 10**11)
    for j in range(101):
        alpha = 1 + (ell-1)*j/100
        a = 1 + (alpha-1)/(2*h)
        b = 1 + (alpha-1)/(2*(1-h))
        assert 1 <= a <= b
        assert 2*h*a-2 == alpha+2*h-3 == 2*alpha-2*(1-h)*b-2
    eps = F(1, 100000)
    last = z
    for j in range(1, 9):
        alpha = 1 + (ell-1)/2**j
        a = 1 + (alpha-1)/(2*h)
        b = 1 + (alpha-1)/(2*(1-h))
        assert 1 + eps < a - eps and b + eps < last - eps
        last = a
print(f"At criticality z={float(z):.10f}, ell={float(ell):.10f}")
print("Tail exponents agree. Eight intermediate windows are disjoint at epsilon=1e-5.")

for nu in (F("0.6572"), F("0.6575"), F("0.658")):
    q, lam, d, e = scales(nu)
    assert 0 < d < e
    sup = F(1, 2) + q*d/e
    envelope = 2*nu*d/(d+e)
    every = nu + F(1, 2) - e/(2*d)
    assert envelope == 1 + 2*(q*d-e/2)/(d+e)
    assert 2*every - 2 == 2*q-e/d
    assert 0 < every < envelope < sup < nu
    print(f"nu={float(nu):.4f} limsup={float(sup):.9f} "
          f"envelope={float(envelope):.9f} every={float(every):.9f}")
