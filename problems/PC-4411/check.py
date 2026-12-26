"""Work in the physical Slater basis, independent of the dressed derivation."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from collections import Counter

axes = tuple((int(k == 0), int(k == 1), int(k == 2)) for k in range(3))


def shift(x, a, sign=1):
    return tuple(y+sign*z for y, z in zip(x, a))


def norm2(x):
    return sum(i*i for i in x)


def parity_move(occ, x, y):
    # The sign of moving an occupied orbital x to an empty orbital y.
    lo, hi = sorted((x, y))
    return -1 if sum(lo < p < hi for p in occ) % 2 else 1


R = 5
filled = {x for x in product(range(-R, R+1), repeat=3) if norm2(x) <= R*R}
holes = {(R, 0, 0), (3, 0, 4), (-3, 4, 0)}
particles = {(R, 1, 1), (3, -1, 4), (-3, 4, -1)}
target = (filled-holes) | particles
total = F(0)
parts = []
for a in axes:
    plus = [p for p in target if shift(p, a) not in target]
    minus = [p for p in target if shift(p, a, -1) not in target]
    for x, y in product(plus, minus):
        X, Y = shift(x, a), shift(y, a, -1)
        if x == y or X == Y:
            continue
        old = (particles - {x, y}) | ({X, Y}-filled)
        missing = (holes | ({x, y} & filled)) - {X, Y}
        if len(old) != 2 or len(missing) != 2:
            continue
        for b in axes:
            for u in old:
                v, = old - {u}
                U, V = shift(u, b), shift(v, b, -1)
                if {U, V} != missing:
                    continue
                mid = (target-{x, y}) | {X, Y}
                assert (mid - old) | missing == filled
                sign = parity_move(target, x, X)
                sign *= parity_move((target-{x}) | {X}, y, Y)
                sign *= parity_move(mid, u, U)
                sign *= parity_move((mid-{u}) | {U}, v, V)
                gap = sum(map(norm2, old))-sum(map(norm2, missing))
                parts.append(F(sign, 4*gap))
                total += parts[-1]
assert len(parts) == 2 and abs(total) == F(1, 4)
print('R=5  two bare collision histories:', *(str(x) for x in parts))
print('absolute three-pair amplitude:', abs(total))

for R in (5, 25, 125, 625):
    counts = Counter()
    for x in range(-R, R+1):
        y0 = isqrt(R*R-x*x)
        for y in range(-y0, y0+1):
            counts[2*isqrt(R*R-x*x-y*y)+1] += 1
    # Sum over energies with multiplicities. This tests the global upper bound.
    majorant = sum(n*sum(m/(r+s)**2 for r, m in counts.items())**2
                   for s, n in counts.items())
    count = sum(1 for v in range(-R, R+1) if abs(v) >= 3
                for u in {isqrt(R*R-v*v), -isqrt(R*R-v*v)}
                if u*u+v*v == R*R)
    print('R=%3d  witness count=%4d  three-pair majorant/R^2=%.6f' %
          (R, count**2, majorant/R**2))
    assert count >= counts[1]-10
    assert majorant/R**2 < 100
