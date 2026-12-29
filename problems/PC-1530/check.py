"""Deterministic, finite checks for the PC-1530 note."""
from fractions import Fraction as F
from itertools import combinations

def path_optimum(v, e):
    n = len(v)
    best = [(0, ())] * (n+1)
    for i in reversed(range(n)):
        options = [(v[i]+best[i+1][0], ((i,i),)+best[i+1][1])]
        if i+1 < n:
            options.append((e[i]+best[i+2][0], ((i,i+1),)+best[i+2][1]))
        best[i] = min(options)
    return set(best[0][1])

for k in range(1, 129):
    z = [F(6)+F((13*i)%17,17) for i in range(k+1)]
    v = [F(6)] + [F(8)]*(k-1) + [z[-1]]
    tail = [z[i]+z[i+1] for i in range(1,k)]
    old = path_optimum(v, [16]+tail)
    new = path_optimum(v, [10]+tail)
    diff = old ^ new
    assert diff == {(i,i+1) for i in range(k)} | {(0,0),(k,k)}
print("one-refresh segments verified for lengths 1 through 128")

v = [6, 8, 9, 8, 6]
x, y = [17, 13, 12, 13], [10, 16, 15, 10]
old = path_optimum(v,x)
def mark(mask):
    after = path_optimum(v,[y[i] if i in mask else x[i] for i in range(len(x))])
    diff = old ^ after
    group = {0}
    for _ in range(len(v)):
        group.update(a for a,b in diff if b in group)
        group.update(b for a,b in diff if a in group)
    return tuple(sorted((a,b,(a,b) in old) for a,b in diff if a in group))
from collections import Counter
coeff = [Counter() for _ in range(5)]
from math import comb
for j in range(5):
    for mask in combinations(range(4),j):
        for i in range(5-j):
            coeff[j+i][mark(mask)] += (-1)**i * comb(4-j,i)
single = Counter(mark([i]) for i in range(4))
single[()] -= 4
assert coeff[1] == single
assert [sum(c.values()) for c in coeff] == [1,0,0,0,0]
print("16 masks, signed derivative l1 norm", sum(abs(u) for u in single.values()))
print("polynomial mass coefficients", [sum(c.values()) for c in coeff])
