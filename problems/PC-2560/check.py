"""Exact coefficient checks for the free boundary, k0 = 1, T = 1.
Only standard Python. Independent direct Liouville polynomials on 2 and 3 sites.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial, comb
from collections import defaultdict


def neighbors(i, n):
    return [j for j in [i - 1, i + 1] if 0 <= j <= n]


def recurrence(n, m):
    a = [[F(int(i == 0))] for i in range(n + 1)]
    for k in range(1, m + 1):
        for i in range(n + 1):
            c = F()
            for j in neighbors(i, n):
                b = [a[i][l] + a[j][l] for l in range(k)]
                c += sum(b[u] * b[v] * b[k-1-u-v]
                         for u in range(k) for v in range(k-u))
            a[i].append(c / (4*k*(4*k+1)))
        assert a[0][-1] >= F(1, 32)**k
    return a[0]


def direct(n, m):
    # p variables first, then q. Each term of L is coefficient, multiplier, derivative index.
    N = n + 1
    terms = []
    for i in range(N):
        terms += [(1, [i], i+N), (-1, [i+N], i)]
        for j in neighbors(i, n):
            for r in [1, 3]:
                for l in range(r+1):
                    terms.append((-(-1)**l * comb(r,l), [j+N]*l+[i+N]*(r-l), i))
    g = {(1,)+(0,)*(2*N-1):1}
    output = []
    for t in range(1, 4*m+1):
        h = defaultdict(int)
        for powers, c in g.items():
            for b, mult, i in terms:
                if powers[i]:
                    v = list(powers)
                    v[i] -= 1
                    for j in mult:
                        v[j] += 1
                    h[tuple(v)] += powers[i]*b*c
        g = {p:c for p,c in h.items() if c}
        if t % 4 == 0:
            k = t//4
            assert max(p[0] for p in g) == 2*k+1
            output.append(g[(2*k+1,)+(0,)*(2*N-1)])
    return output


for n in [1,2]:
    a = recurrence(n, 12)
    lhs = direct(n, 3)
    rhs = [(-1)**k*factorial(4*k+1)*a[k] for k in range(1,4)]
    assert lhs == rhs
    print("sites", n+1, "signed coefficients k=1..3", lhs)
for n in [3,5,12]:
    recurrence(n,12)
print("32^(-k) comparison through k=12 on 2,3,4,6,13 sites passed")
for cap in [3, 5, 10, 20, 50]:
    k = 1
    while factorial(4*k+1)**2*factorial(2*k+1) <= 32**(2*k)*cap**(8*k):
        k += 1
    print("T=1 angular cut-off", cap, "first k exceeding the compact-support bound", k)
