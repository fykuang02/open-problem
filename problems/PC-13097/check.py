"""Finite checks for the three-site quasi-quantum energy calculation."""
from math import exp, pi, sin, sqrt, cos, ceil
from fractions import Fraction as Q
from itertools import combinations


def triples(t, n):
    b = t**(1/3) / 200
    R, q = 1/(100*b), 32*b*b
    f = [exp(-(j/R)**2) for j in range(n)]
    assert max(sum(sin(9*pi*b*f[abs(i-j)]/2) for j in range(n)
                   if i != j) for i in range(n)) < 1
    assert sqrt(1-q) + sqrt(2*(b+q)) + 1/3 < sqrt(3)
    assert q*(1-f[1])/4 - t*b*f[1] <= -t*b/2
    total = 0
    for i, j, k in combinations(range(n), 3):
        u, v, w = f[j-i], f[k-i], f[k-j]
        assert 1 - b*(u+v+w) > 0
        a, d, h = (1+b*(u+v-w), 1+b*(u+w-v), 1+b*(v+w-u))
        p, r, s = [1-q+(b+q)*z for z in (u, v, w)]
        assert abs(p - (1-q-b*(2+u+v+w)+b*(2+2*u+v+w)+q*u)) < 1e-14
        # Sylvester criterion for the single-flip sector.
        assert a > 0 and a*d-p*p > 0
        assert a*d*h+2*p*r*s-a*s*s-d*r*r-h*p*p > -1e-14
        total += 1
    print("t", t, "triple matrices checked", total)


def physical(t):
    n = ceil(10/sqrt(t))
    a = [sqrt(2/(n+1))*sin(i*pi/(n+1)) for i in range(1, n+1)]
    amps = {0: 1.0}
    for i, j in combinations(range(n), 2):
        amps[(1 << i) | (1 << j)] = -0.5*a[i]*a[j]
    D = sum(x*x for x in amps.values())
    edge = sum(x*x for k, x in amps.items() if k & 1) / D
    swap, zz = edge*(1-edge), 0.0
    for i in range(n-1):
        mask = 3 << i
        for k, x in amps.items():
            y = amps.get(k ^ mask, 0)
            zz += x*y / D
            if k & mask in (1 << i, 2 << i):
                swap += (x-y)**2 / (4*D)
    assert swap <= pi*pi / (2*(n+1)**2)
    assert zz <= -0.2 and swap + t*zz < -0.1*t
    print("physical trial", n, "swap, ZZ", round(swap, 9), round(zz, 9))


for t in (1/27, 1/125, 1/1000):
    triples(t, 32)
for t in (1/16, 1/49, 1/100):
    physical(t)
for m in range(3, 201):
    n = 1000*m
    u = Q(1, 1000*m)
    t = u**3
    M = 2*((m+1)//2)
    delta = -138*n*u**4 - 138*t + (n-1)*t/(M-1)
    assert delta >= Q(7, 10)*n*t/m
print("window inequalities exact for lengths 3 to 200")
