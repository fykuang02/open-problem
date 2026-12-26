"""Check the deficit identity and sharpness for every binary half mask up to 14 cells."""
from fractions import Fraction as F
from itertools import combinations, groupby
from math import lcm

def phi(a):
    z = a.index(False)
    return sum((len(list(g))**2 for k, g in groupby(a[z:]+a[:z]) if k), 0)

for n in range(2, 15, 2):
    cases = eq = 0
    for ones in combinations(range(n), n//2):
        a = [i in ones for i in range(n)]
        u = F(phi(a), n*n)
        for p in range(2, n+1):
            N = lcm(n, p)
            b = [all(a[((i+j*N//p) % N)*n//N] for j in range(p)) for i in range(N//p)]*p
            w = F(phi(b), N*N)
            m = F(sum(b), N)
            d = F(1,2)-m
            v = m/p+d/(1-m)
            C = m*m-3*m/2+1-(1-m)*(2-m)/p
            rhs = F(1,4)-m*d*C/(1-m)**2
            assert rhs == m/(2*p)+v*d/(1-m)+(p-1)*m*m/p
            assert C >= m*m/2 and u+(p-1)*w <= rhs <= F(1,4)
            if u+(p-1)*w == F(1,4):
                assert m in (0, F(1,2))
                eq += 1
            cases += 1
    print("cells", n, "mask-denominator pairs", cases, "sharp", eq)
