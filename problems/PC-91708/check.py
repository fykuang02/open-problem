"""PC-91708. Run python check.py with assertions enabled. Standard library."""
from fractions import Fraction as Q
from itertools import product
from math import lcm

delta, cap, z = Q(1, 20), Q(1, 25), Q(9, 4)
K, M = 8, 12
cost = (Q(1, 2) + delta / 4, delta / 2, delta / 4 + cap / 2)
moves = ((1, 0), (0, 1), (-1, 0), (0, -1))
states = list(product(range(K), range(K), range(M), range(2)))
idx = {s: i for i, s in enumerate(states)}
weight = {(j, b): cost[j]*z**(j-b) for j in range(3) for b in range(2)}
D = lcm(*(v.denominator for v in weight.values()))


def transitions(x, y, u, a):
    for j in range(3):
        dx, dy = moves[(u + j) % 4]
        x, y = (x + dx) % K, (y + dy) % K
        for b in (0, 1):
            if j == 2 and a == b == 0:
                continue
            yield idx[x, y, (u + j - b) % M, b], int(weight[j, b] * D)


rows = [list(transitions(*s)) for s in states]
# Both separator states contract in this positive weighted norm.
h = [10 if a == 0 else 12 for x, y, u, a in states]
slack = [D*h[i] - sum(w*h[k] for k, w in row) for i, row in enumerate(rows)]
assert min(slack) > 0

# Obtain a supersolution by rounded fixed point iteration and a final shift.
# Only its verified inequalities and entrance values enter the certificate.
S = 10**12


def certify(start):
    reward = [S * int((x, y, u) == (0, 1, 2) and (start or a))
              for x, y, u, a in states]
    v = [0]*len(states)
    for _ in range(240):
        v = [reward[i] + sum(w*v[k] for k, w in row)//D
             for i, row in enumerate(rows)]
    shift = max(0, max((D*(reward[i]-v[i]) + sum(w*v[k] for k, w in row))
                       // slack[i] + 1 for i, row in enumerate(rows)))
    v = [a + shift*b for a, b in zip(v, h)]
    assert all(D*(v[i]-reward[i]) >= sum(w*v[k] for k, w in row)
               for i, row in enumerate(rows))
    assert min(v) >= 0
    return Q(v[idx[0, 0, (-start) % M, start]], S)


if __name__ == "__main__":
    assert __debug__
    fs, fr = certify(0), certify(1)
    total = cost[2] + (fs + fr/z)/z**2
    print("states per initial separator", len(states), "common denominator", D)
    print("minimum contraction slack", min(slack), "entrance bounds", fs, fr)
    print("excursion bound", total, float(total))
    assert total < Q(391, 10000) < cap
