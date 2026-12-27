"""Exercise the cell exchange with genuine point positions in two dimensions."""
from itertools import product
from math import exp, sqrt
from random import Random

rng = Random(5213)
factor = 160 * 41 * exp(-15)
print("d=2 K=R=theta=1 z=80e: 2Dp = %.10f" % factor)
assert factor < 0.0021
cells = list(product(range(-9, 10), repeat=2))
def dist(i, j):
    return max(abs(i[0]-j[0]), abs(i[1]-j[1]))

def deficits(conf):
    total = 0
    for c, pts in conf.items():
        if len(pts) > 1:
            continue
        for x, y in pts:
            live = any((x-u)**2 + (y-v)**2 <= 1
                       for i, j in product(range(-2, 3), repeat=2)
                       for u, v in conf.get((c[0]+i, c[1]+j), ())
                       if (x, y) != (u, v))
            total += int(not live)
    return total

def sample():
    return {i: [((i[0]+rng.random())/sqrt(2), (i[1]+rng.random())/sqrt(2))
                for _ in range(1 if rng.random() < 0.08 else 2)]
            for i in cells}

exchanges = 0
for _ in range(20):
    a, b = sample(), sample()
    # Make a saturated annulus and leave the outside arbitrary.
    for i in cells:
        if 3 <= dist(i, (0, 0)) <= 6:
            for c in (a, b):
                if len(c[i]) < 2:
                    c[i].append((i[0]/sqrt(2), i[1]/sqrt(2)))
    for i in [(0, 0), (0, 1), (-1, 0), (0, -1), (1, 0),
              (1, 1), (-1, 1), (-1, -1), (1, -1)]:
        a[i] = []
    a[0, 0] = [(0.35, 0.35)]
    bad = {i for i in cells if min(len(a[i]), len(b[i])) <= 1}
    C = {(0, 0)}
    while True:
        nxt = C | {i for i in bad if min(dist(i, j) for j in C) <= 4}
        if nxt == C:
            break
        C = nxt
    assert max(dist(i, (0, 0)) for i in C) <= 2
    before = deficits(a), deficits(b)
    for i in cells:
        if min(dist(i, j) for j in C) <= 2:
            a[i], b[i] = b[i], a[i]
    after = deficits(a), deficits(b)
    assert sum(before) == sum(after)
    exchanges += before != after
assert exchanges
print("joint deficit preserved in 20 exchanges, separate totals changed in", exchanges)
for k in range(1, 101):
    assert max(n*(k+1-n) for n in range(k+1)) == (k+1)**2//4
print("cell deficit extremum checked for K=1,...,100")
