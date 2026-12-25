"""Independent local identity and crossing potential checks."""
from fractions import Fraction as R
from math import exp, comb, factorial


# Jets (function, spatial derivative) for a time segment at a fixed x.
def add(p, q):
    return (p[0]+q[0], p[1]+q[1])


def scale(a, p):
    return tuple(a*t for t in p)


def mul(p, q):
    return p[0]*q[0], p[0]*q[1]+p[1]*q[0]


a, c, b, h = R(5, 4), R(7, 4), R(3, 2), R(2, 9)


def g(X):  # F=x^3*y + x*y^2
    x, y = X
    return [scale(1/(b-a), add(scale(3, mul(mul(x, x), y)), mul(y, y))),
            scale(1/(b-c), add(mul(mul(x, x), x), scale(2, mul(x, y))))]


def verify(X, U):
    delta = [scale(-h*v, u) for v, u in zip((a, c), U)]
    prev = [add(x, scale(-1, d)) for x, d in zip(X, delta)]
    gp, gn = g(prev), g(X)
    lhs = sum(mul(gi, u)[0] - gj[0]*p[1] + h*v*mul(gi, u)[1]
              for gi, gj, u, p, v in zip(gn, gp, U, prev, (a, c)))
    rhs = 0
    # Simpson integration is exact for degree <= 3.
    for s, w in [(0, R(1, 6)), (R(1, 2), R(2, 3)), (1, R(1, 6))]:
        xy = [add(p, scale(s, d)) for p, d in zip(prev, delta)]
        x, y = xy
        divergence = sum(mul(add(gi, scale(-1, gj)), d)[1]
                         for gi, gj, d in zip(g(xy), gn, delta))
        wedge = (3*x[0]**2+2*y[0])*(1/(b-a)-1/(b-c)) * (
            delta[1][0]*x[1] - delta[0][0]*y[1])
        rhs += w*(divergence+wedge)
    assert lhs == rhs
    return lhs


for j in (1, 2, -3):
    x = [(R(j), R(1, 5)), (R(3-j), R(-2, 5))]
    u = [(v, R(j*i+1, 7)) for i, (_, v) in enumerate(x)]
    print("strip equality, common value", verify(x, u))


# Direct gamma overlap at nonnegative difference d, unit time step.
def overlap(d, A, B, k):
    n = k-1
    r = 1/A+1/B
    return exp(-d/A)/(A*B)**k * sum(
        comb(n, j)*d**(n-j)*comb(n+j, j)*factorial(j)/factorial(n)
        / r**(n+j+1) for j in range(n+1))


for d in (-4, -1, 0, 1, 4):
    A, B = (2., 1.) if d >= 0 else (1., 2.)
    v = sum(overlap(abs(d), A, B, k) for k in range(1, 61))
    cap = min(1., exp(d/2))
    assert .97*cap < v < cap
    print("shift", d, "60 terms %.7f, envelope %.7f" % (v, cap))
