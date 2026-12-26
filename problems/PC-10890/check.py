"""Exact directed cycle products of the three edge matrices, including frequency ties."""
from math import lcm, prod
from itertools import permutations
from collections import defaultdict
from fractions import Fraction as F

# Encode a Gaussian integer a+i*b by a pair of ordinary integers.
def mul(u, v):
    a, b = u
    c, d = v
    return (a*c-b*d, a*d+b*c)


def add(table, key, value):
    a, b = table[key]
    table[key] = (a+value[0], b+value[1])


def coeff(u):
    k = len(u)
    L = lcm(*(abs(a-b) for a in u for b in u if a != b))
    edges = {}
    for d in set(a-b for a in u for b in u if a != b):
        m = L//d
        entries = []
        for s in (1, -1):
            # Original real 2x2 basis. Degree j entries scaled by 2 L^j.
            entries += [(0, 0, 1, s*d, (0, -s*m)),
                        (1, 1, 1, s*d, (0, -s*m)),
                        (0, 1, 1, s*d, (m, 0)),
                        (1, 0, 1, s*d, (-m, 0)),
                        (0, 1, 2, s*d, (0, s*m*m)),
                        (1, 0, 2, s*d, (0, s*m*m)),
                        (1, 0, 3, s*d, (2*m**3, 0))]
        edges[d] = entries
    answer = defaultdict(lambda: (0, 0))
    for order in permutations(u[1:]):
        path = (u[0],)+order+(u[0],)
        state = {(0, 0, 0, 0): (1, 0), (1, 1, 0, 0): (1, 0)}
        for step, (a, b) in enumerate(zip(path, path[1:]), start=1):
            fresh = defaultdict(lambda: (0, 0))
            for (i, j, m, freq), val in state.items():
                for row, col, power, q, z in edges[a-b]:
                    if row == j and m+power <= step+2:
                        add(fresh, (i, col, m+power, freq+q), mul(val, z))
            state = fresh
        for (i, j, m, freq), val in state.items():
            if i == j:
                add(answer, (m, freq), val)
    return {(m, q): tuple(F((-1)**(k-1)*x, 2**(k+1)*L**m) for x in z)
            for (m, q), z in answer.items() if z != (0, 0)}


for u in [(0, 1, 2), (-1, 1, 4), (0, 1, 2, 3), (0, 2, 5, 9, 12), tuple(range(6))]:
    k = len(u)
    ans = coeff(u)
    assert all(m == k+2 for m, q in ans)
    assert all(q == 0 or q//2 in {a-b for a in u for b in u} for m, q in ans)
    predicted = defaultdict(lambda: (0, 0))
    phase = [(1, 0), (0, -1), (-1, 0), (0, 1)][k % 4]
    for a in u:
        for b in u:
            if a == b:
                continue
            P = F((-1)**(k-1))*F(2)**(k-4)*F(a-b)**(k-6)
            P /= prod((a-v)*(v-b) for v in u if v not in (a, b))
            add(predicted, (k+2, 2*(a-b)), (phase[0]*P, phase[1]*P))
    assert all(ans.get(key, (0, 0)) == val for key, val in predicted.items())
    print("points", u, "power", k+2, "constant", *ans.get((k+2, 0), (0, 0)),
          "outer harmonic", *ans[(k+2, 2*(max(u)-min(u)))])
print("exact cycle expansion and collected pair coefficients passed")
