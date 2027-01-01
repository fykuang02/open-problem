from fractions import Fraction as F
from itertools import product
from math import log

moves = [(1,1),(-1,1),(1,-1),(-1,-1)]
weights = [F(1), F(21,20), F(9,8), F(3)]
tested = 0
for signs in product(range(4), repeat=4):
    x = y = 0
    sites = {(0, 0)}
    for step in signs:
        dx, dy = moves[step]
        x += dx
        y += dy
        sites.add((x,y))
    if y <= 0 or len(sites) != 5:
        continue
    for wt in product(weights, repeat=4):
        integrated = F(0)
        for lo, hi in zip(weights,weights[1:]):
            if lo >= 2:
                break
            j = m = d = 0
            for step, w in zip(signs,wt):
                if moves[step][1] < 0 or w > lo:
                    j += 1
                else:
                    m += 1
                    d += moves[step][0]
            assert m <= y + 2*j and d >= x-j
            integrated += (min(hi,2)-lo)*j
        assert integrated <= sum(wt)-y
        tested += 1
print("simple four-step weighted paths", tested)
# Gamma = A = 1. Omit unknown constant on lower side.
for k in [10,100,1000,10000]:
    t = 1/k
    delta = t**2
    low = t*(-1/(t-delta)+2*log(delta)-log(log(1/delta)+1))
    high = t*(-1/t+log(t))
    assert low < high < -1
    print(k, "scaled log expressions", round(low,6), round(high,6))
