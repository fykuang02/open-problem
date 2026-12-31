from fractions import Fraction as F
from math import comb

# Single atom at z=1, Q=z^(-2)+1, P=((1+z)/2)^d.
last = None
for d in (16, 64, 256, 1024):
    a = [F(comb(d,k),2**d) for k in range(d+1)] + [F(0), F(0)]
    poly = [a[k]+a[k+2] for k in range(d+1)]
    error = 2-sum(poly)
    cost = sum(v*v for v in poly)
    assert error == F(d+1,2**d)
    assert cost <= 4*F(comb(2*d,d),4**d)
    if last is not None:
        assert cost < last
    last = cost
    print('degree',d,'atom error %.4g, Haar norm squared %.6f' % (float(error),float(cost)))
