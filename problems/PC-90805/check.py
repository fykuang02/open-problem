"""Exact test of compensating-ion rounding on connected shell grids."""
from fractions import Fraction as F
from itertools import product
from random import Random
rng = Random(5827)
for n in (5, 9, 13):
    cells = {x for x in product(range(n), repeat=3)
             if min(*x, *(n-1-j for j in x)) <= 1}
    parent = {}
    order = []
    stack = [(min(cells), None)]
    while stack:
        x, p = stack.pop()
        if x in parent:
            continue
        parent[x] = p
        order.append(x)
        for j in range(3):
            for sign in (-1,1):
                v = list(x)
                v[j] += sign
                if tuple(v) in cells:
                    stack.append((tuple(v), x))
    assert len(order) == len(cells)
    masses = [F(rng.randrange(-49,50), 101) for _ in order[:-1]]
    masses.append(round(sum(masses))-sum(masses))
    assert max(map(abs, masses)) < F(1,2)
    partial = F(0)
    defect = {}
    charges = []
    for x, w in zip(order, masses):
        q = round(partial+w)-round(partial)
        partial += w
        assert q in (-1,0,1)
        charges.append(q)
        defect[x] = q-w
    for x in reversed(order[1:]):
        assert abs(defect[x]) <= 1
        defect[parent[x]] += defect[x]
    assert defect[order[0]] == 0
    assert sum(charges) == sum(masses)
    print("Side, cubes, integer total, max subtree flux in charge units:",
          n, len(order), sum(charges), max(map(abs, defect.values())))
