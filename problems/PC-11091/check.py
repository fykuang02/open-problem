from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb, sqrt


def sweep(bits):
    u = [0, *bits, 0]
    for j in range(len(u) - 1):
        if u[j] == u[j+1] == 1:
            u[j] = u[j+1] = 0
    assert all(a + b <= 1 for a, b in zip(u, u[1:]))
    return tuple(u[1:-1])


for p in [F(1, 8), F(2, 5), F(1, 2)]:
    q = 1 - p
    n = 12
    out = defaultdict(F)
    for x in product(range(2), repeat=n):
        out[sweep(x)] += p**sum(x) * q**(n-sum(x))
    assert len(out) == sum(comb(n-j+1, j) for j in range(n//2 + 1))
    for y in (F(1), F(1, 3), F(4)):
        a, b = F(1), F(0)
        for _ in range(n):
            a, b = q*a + (p + q*y)*b, p*a
        assert a + y*b == sum(w*y**sum(z) for z, w in out.items())
    a = out[(1, 0, 0, 0, 1, 0)*2]
    b = out[(0, 1, 0, 0, 1, 0)*2]
    assert a / b == (1 + (p/q)**2)**2
    print("p", p, "states", len(out), "equal-density ratio", a/b)
m = lambda p: p*(1-p)/(1+p)
peak = sqrt(2)-1
assert m(peak) > m(peak-0.001) and m(peak) > m(peak+0.001)
print("maximum defect fraction", m(peak))
