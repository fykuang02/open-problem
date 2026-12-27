"""Local geometry and acceptance bounds, with no quench or simulation fit."""
from fractions import Fraction
from itertools import product
from math import comb, erfc, exp, sqrt

for d in (2, 3):
    V = list(product(range(5), repeat=d))
    edges = {frozenset((i, i[:k] + ((i[k]+1) % 5,) + i[k+1:]))
             for i in V for k in range(d)}
    m = 4*d-2
    for e in edges:
        a, b = e
        perm = {a:b, b:a}
        after = {frozenset(perm.get(i, i) for i in pair) for pair in edges}
        assert len(edges-after) == len(after-edges) == m
    # Uniform E in {0,1}, beta = log(4), tilt gives p(E=1)=1/5.
    A = Fraction(0)
    for x, y in product(range(m+1), repeat=2):
        px = Fraction(comb(m,x)*4**(m-x), 5**m)
        py = Fraction(comb(m,y), 2**m)
        A += px*py*min(1, Fraction(4)**(x-y))
    upper = Fraction(9, 10)**m
    assert A < upper
    print("d", d, "edges", len(edges), "m", m)
    print("binary A", A, "upper", upper)
    for beta in (1, 2, 3):
        g = erfc(beta*sqrt(m)/2)
        assert g < exp(-m*beta**2/4)
        print("Gaussian beta", beta, "A %.10g half-time lower %.10g" % (g, 1/(4*g)))
    print("a=3/2 log half-time cubic coefficient lower", Fraction(m, 4))
