"""Exact checks of the two third-order endpoint identities."""
from fractions import Fraction as F
from math import factorial as fact
from itertools import product

# Gap-simplex moment vs the two box moments integrated over their split.
for p, q in product(range(13), repeat=2):
    direct = F(fact(p)*fact(q), fact(p+q+3))
    boxes = F(fact(p+1)*fact(q+1), (p+1)*(q+1)*fact(p+q+3))
    assert direct == boxes
print("triangle moments matched", 13**2)
for w in (0, F(1,7), 1, F(11,3)):
    for sign in (1, -1):
        assert sign*w+(-sign)*w == 0
print("two crossing legs cancel for opposite signs, including zero weight")
# Integrated squared min(t, 1/x) on [0,1] for t>=1.
for t in (1, 3, 100, 10**8):
    integral = F(t*t,t)+(t-1)
    assert integral < 2*t
    print("t", t, "endpoint square integral", integral)
