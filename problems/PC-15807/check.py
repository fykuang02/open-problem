"""Finite register, two-layer partition and symmetrized update tests."""
from itertools import product
from math import cosh, exp, log, sqrt, gcd

signs = (-1, 1)
for r in range(1, 6):
    for n in range(1, r+3):
        # A string of n+r spins parametrizes every open register history.
        col = {}
        physical = set()
        for x in product(signs, repeat=n+r):
            out = tuple((x[i], x[i+r]) for i in range(n))
            boundary = x[:r], x[n:]
            col.setdefault(boundary, set()).add(out)
            physical.add(out)
        assert all(len(a) == 1 for a in col.values()) if n <= r else True
        if n <= r:
            assert len(physical) == 4**n
        if n >= r:
            assert len(col) == 4**r
            assert sum(map(len, col.values())) == len(physical)
    for L in range(2*r+3, 31):
        left = set(product(range(L), repeat=2))
        sizes = []
        while left:
            x, y = left.pop()
            orbit = {((x+r*i) % L, (y+r*j) % L)
                     for i, j in product(range(L), repeat=2)}
            sizes.append(len(orbit))
            left -= orbit
        assert sizes == [(L//gcd(L, r))**2]*gcd(L, r)**2
print('register rank transitions r=1..5 and torus components: OK')
for J in (0., .3, .6, .9):
    K = log(cosh(2*J))/2
    for x, y in product(signs, repeat=2):
        weight = sum(exp(J*t*(x+y)) for t in signs)
        assert abs(weight-2*exp(K*(1+x*y))) < 1e-12
    for context in product(signs, repeat=6):
        weights = [4*cosh(J*(sum(context[:3])+t)) *
                     cosh(J*(sum(context[3:])+t)) for t in signs]
        p = [x/sum(weights) for x in weights]
        for i, j in product(range(2), repeat=2):
            projector = sqrt(weights[i]*weights[j])/sum(weights)
            assert abs(projector - sqrt(p[i])*p[j]/sqrt(p[j])) < 1e-13
print('decoration identity and 256 conditional projections: OK')
