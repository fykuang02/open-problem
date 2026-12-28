"""Exact checks of the edge identities and weighted Fourier estimates."""
from fractions import Fraction as Q
from itertools import product


def point(t):
    return ((1-t*t)/(1+t*t), 2*t/(1+t*t))


circle = [point(Q(k, 3)) for k in range(-18, 19)] + [(Q(-1), Q(0))]


def primitive(p, j):
    return (p[1], -p[0])[j]


def edge(p, q, j):
    delta_sin = p[0]*q[1] - p[1]*q[0]
    delta_cos = p[0]*q[0] + p[1]*q[1]
    dif = primitive(q, j)-primitive(p, j)
    anti = (p[j]-q[j])*delta_sin/2
    remainder = dif*(delta_cos-1)/2
    assert dif+anti+remainder == p[j]*delta_sin
    assert dif-anti+remainder == q[j]*delta_sin


for a, b, j in product(circle, circle, range(2)):
    edge(a, b, j)
print("rational edge identities", len(circle)**2 * 2)

weights = (10000, 9144, 5417, 2675, 1257)


def w(k):
    return weights[min(4, abs(k))]


def ratio(u, v):
    def f(i, j):
        return w(i)*w(j)
    den = (u*u+v*v)*f(u, v)
    iso = Q(abs(u-v)*(f(u-1, v+1)+f(u+1, v-1)), 2*den)
    act = Q(abs(u)*(f(u,v+1)+f(u-2,v+1)+f(u,v-1)+f(u+2,v-1))
            + abs(v)*(f(u-1,v)+f(u-1,v+2)+f(u+1,v)+f(u+1,v-2)), 4*den)
    return iso, iso + act


points = {(u, v): ratio(u, v) for u, v in product(range(-31, 32), repeat=2)
          if u or v}
print("charge pairs checked", len(points))
for j in range(2):
    best = max(points.values(), key=lambda v:v[j])[j]
    key = next(k for k, v in points.items() if v[j] == best)
    print("endpoint A", j, "max", best, "attained at", key)
    assert best <= Q(387, 500) + j*Q(3, 4)
    assert Q(16*(1+j), 32) < best
assert w(0) < 8*w(4)
