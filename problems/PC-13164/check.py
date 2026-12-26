"""Exact orbit geometry and independent polynomial moments on S^2."""
from fractions import Fraction as Q
from itertools import permutations, product, combinations
from math import prod, factorial


def rotate5(a):
    x, y, z = a
    return (-3*x-4*y, 4*x-3*y, 5*z)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


V = {tuple(x*s for x, s in zip(p, signs))
     for p in permutations((1, 4, 5)) for signs in product((-1, 1), repeat=3)}
centers = {tuple(5*x for x in a) for a in V} | {rotate5(a) for a in V}
assert len(centers) == 96
assert all(dot(a, a) == 1050 for a in centers)
cosmax = max(Q(dot(a, b), 1050) for a, b in combinations(centers, 2))
print("centers", len(centers), "largest pair cosine", cosmax)
for s in (Q(1, 10000), Q(1, 20000)):
    assert cosmax < 2/(1+s)**2 - 1
    for n in ((1, 0, 0), (1, 1, 0), (1, 1, 1)):
        assert max(dot(a, n)**2 for a in V)*(1+s)**2 < 42*dot(n, n)
    # Simpson rule is exact here because the integrand is quadratic.
    a = 1/(1+s)
    integrand = lambda z: ((1+s)*z-1)**2
    E = len(centers)*(1-a)*(4*integrand((1+a)/2)+integrand(1))/12
    assert E/s**3 == 16/(1+s)
    print("s", s, "E/s^3", E/s**3)


def moment(p):
    if any(i % 2 for i in p):
        return Q(0)
    return Q(prod(prod(range(1, i, 2)) for i in p), prod(range(1, sum(p)+2, 2)))


def fourth_powers(rows):
    out = {}
    for a in rows:
        for i in range(5):
            for j in range(5-i):
                p = i, j, 4-i-j
                c = Q(factorial(4), prod(factorial(v) for v in p))
                out[p] = out.get(p, 0) + c*prod(x**v for x, v in zip(a, p))
    return out


def inner(f, g):
    return sum(a*b*moment(tuple(i+j for i, j in zip(p, q)))
               for p, a in f.items() for q, b in g.items())


basis = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
f = fourth_powers(basis)
g = fourth_powers([tuple(Q(y, 5) for y in rotate5(v)) for v in basis])
d = {p: f[p]-g[p] for p in f}
variance = inner(f, f) - inner(f, {(0, 0, 0): 1})**2
assert inner(f, f) == inner(g, g) and variance > 0
ratio = inner(d, d)/(2*variance)
assert (1-ratio)**2 <= Q(5, 9)
print("quartic comparison E/(2 Var)", ratio)
