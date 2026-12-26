"""Finite tests of analytic branch cancellation and one-sided kernel estimates."""
from fractions import Fraction as F
from itertools import product

# A trace vector vanishing to different orders along different analytic arcs.
# Multiplication by inverse quadratic weight is injective but poorly conditioned.
weights = [1, 5, 17, 65, 257]
orders = []
for p, q in ((1, 1), (3, 1), (2, 3), (5, 2)):
    minimum = min(2*p, p+q, 3*q)
    leading = [int(h == minimum) for h in (2*p, p+q, 3*q, 3*p+q, 7*q)]
    assert any(leading)
    orders.append(minimum)
    for den in (10, 100, 1000):
        t = F(1, den)
        x,y = t**p, t**q
        v = [x*x, x*y, y**3, x**3*y, y**7]
        u = [a/w for a,w in zip(v, weights)]
        assert sum(a*a for a in v) <= 257**2 * sum(a*a for a in u)
        limit = sum(F(a,w*w) for a,w in zip(leading, weights))/sum(leading)
        ratio = sum(a*a for a in u)/sum(a*a for a in v)
        assert abs(limit-ratio) <= 5*t*t
print("analytic arc orders, before and after injection:", orders)

# Finite symmetric pair arrays with a row made small by a sixth-order zero.
# The count normalization cancels on both sides of the kernel inequality.
for den in (2, 10, 1000):
    h = [F(1,(1+i*i)**2) for i in range(18)]
    z = [F(1), F(1,den**6)] + [F(1)]*16
    P = [[h[i]*h[j]*z[i]*z[j]*(1+(i-j)**2 % 3) for j in range(18)]
         for i in range(18)]
    rho = list(map(sum, P))
    assert all(P[i][j] <= 3*rho[i]*h[j] for i,j in product(range(18),repeat=2))
    sq = [[P[i][j]**2/(rho[i]*rho[j]) for j in range(18)] for i in range(18)]
    strip = sum(sum(row) for row in sq[:7])
    assert strip <= 3*sum(h)
    tail = sum(sum(row[7:]) for row in sq[7:])
    mixed = sum(sum(row[7:]) for row in sq[:7])
    assert sum(map(sum,sq)) == strip + mixed + tail
    print("denominator",den,"one-sided squared norm below", -((-strip*1000)//1),"/ 1000")
# Threshold for a cubic inverse singularity in three dimensions.
for p in (1,2,3,4):
    shell_ratio = F(2)**(p-3)
    assert (shell_ratio < 1) == (p < 3)
print("dyadic inverse-density integrability threshold checked")
