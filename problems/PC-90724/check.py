"""A finite sliding-slab check using exact rational arithmetic."""
from fractions import Fraction as F
from itertools import product
from math import isqrt

# A square array of staggered columns with omissions on a torus.
# Horizontal coordinates are quarter units. Heights are tenths.
side = 24
M = 9
pts = [(4*i, 4*j, 10*k + (3*i+j+k) % 3 + 2*k)
       for i, j, k in product(range(6), range(6), range(7))
       if (2*i+3*j+k) % 13 and 10*k + (3*i+j+k) % 3 + 2*k < M*10]
def close(a, b):
    return sum(min(abs(x-y), side-abs(x-y))**2
               for x, y in zip(a[:2], b[:2])) < (F(9,10)*4)**2
gaps = []
for p in pts:
    g = min([10] + [q[2]-p[2]-10 for q in pts
                    if q[2] > p[2] and close(p, q)])
    assert 0 <= g <= 10
    gaps.append(g)
total = 0
for u in range(10*(M+1)):
    above = [q for q in pts if u < q[2] <= u+10]
    witnesses = [p for p,g in zip(pts, gaps) if p[2] <= u < p[2]+g]
    for p in witnesses:
        assert not any(close(p,q) for q in above)
    assert len({p[:2] for p in witnesses}) == len(witnesses)
    total += len(witnesses)
assert total == sum(gaps)
print("Sites:", len(pts))
print("Integrated witnesses = total capped gaps:", F(total,10))
print("Unlinked sites:", gaps.count(10))
# Integer scale comparison, with illustrative t values.
for t in (100, 10000, 1000000):
    r = isqrt(t)
    print("t, R, (R^2/t), (R^3/t):", t, r, F(r*r,t), F(r**3,t))
