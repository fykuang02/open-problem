"""Finite certificates and an exhaustive test of path sampling and erasure."""
from fractions import Fraction as F
from itertools import product
from math import factorial

# Two-point example. Rational upper bound for U(1,2) by two chosen paths.
p, c, delta = F(1,10), F(4999,5000), F(3,10000)
n = 10**6
law_minus = [(0,p),(10,1-p)]
law_plus = [(1,F(1,2)),(F(10001,10000),F(1,2))]
upper = F(0)
for edges in product(law_minus,law_minus,law_minus,law_plus):
    w = F(1)
    for _, prob in edges:
        w *= prob
    upper += w*min(sum(x for x,_ in edges[:3]),edges[3][0])
assert upper < c*(1-delta)
ex = sum(F(1,factorial(j)) for j in range(10))+F(2,factorial(10))
eminus10 = 1/sum(F(10**j,factorial(j)) for j in range(30))
assert ex < F(272,100) and eminus10 < F(1,20000)
assert 3*ex*(p+(1-p)*eminus10) < F(5,6)
power = 36/delta
assert power == 120000 and F(5,6)**4 < F(1,2)
assert 8*n*n < 2**44 and n//4-44 > power
print("two-path upper", upper, "homogeneous lower", c*(1-delta))
print("certified gap at least", c*(1-delta)-upper)
print("bad block probability below 2^(-%d), target 2^(-%d)" % (n//4-44,power))

# Check last-edge retention in the loop erasure on many paths with obscure
# resets at a different point in the same tile. All lengths in lattice units.
dirs = [(0,1),(0,-1),(1,0),(-1,0)]
samples = resets = 0
for steps in product(dirs, repeat=8):
    x = y = 0
    for size in (1,2,3):
        samples += 1
        x = y = a = b = 0
        coarse = [(0,0)]
        retained = []
        previous = 0
        for j,(dx,dy) in enumerate(steps,1):
            x += dx
            y += dy
            if max(abs(x-a), abs(y-b)) < size:
                continue
            box = (x//size,y//size)
            assert max(abs(i-h) for i,h in zip(box,coarse[-1])) == 1
            if box in coarse:
                i = coarse.index(box)
                coarse = coarse[:i+1]
                retained = retained[:i]
                resets += 1
            else:
                retained.append((previous,j,coarse[-1],(a//size,b//size)))
                coarse.append(box)
            previous, a, b = j,x,y
        assert len(coarse) == len(set(coarse))
        assert all(e[2] == e[3] for e in retained)
        assert all(e[1] <= f[0] for e,f in zip(retained,retained[1:]))
        assert len(retained) >= abs(y)//size-1
        if x == 0 and y > 0 and y%size == 0:
            assert len(retained) >= y//size-1
print(samples, "path and tile-size pairs,", resets, "loop removals")
