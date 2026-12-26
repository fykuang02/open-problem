"""Finite checks for the two physical-time comparisons."""
from fractions import Fraction as F
from itertools import product
from math import sqrt, log


# Each step of a symmetric walk, with its current maximum tracked.
law = {(0, 0): F(1)}
for k in range(1, 41):
    fresh = {}
    for (x, high), p in law.items():
        for y in (x-1, x+1):
            z = (y, max(high, y))
            fresh[z] = fresh.get(z, 0)+p/2
    law = fresh
    maximum = sum(h*p for (_, h), p in law.items())
    hitting_sum = sum(sum(p for (_, h), p in law.items() if h >= j)
                      for j in range(1, k+1))
    assert maximum == hitting_sum and float(maximum) <= 2*sqrt(k)
print(f"potential entrants at 40 jumps per exterior side, unit density {float(maximum):.9f}")

# One empty endpoint can absorb a fictitious budget of right jumps
# precisely balanced by returns, with no genuine legal departure left.
def stabilize(initial, stacks):
    z = list(initial)  # -1 denotes asleep
    od = [0]*len(z)
    while any(x > 0 for x in z):
        i = next(i for i, t in enumerate(z) if t > 0)
        if od[i] == len(stacks[i]):
            return None
        j = stacks[i][od[i]]
        od[i] += 1
        if j == 0:
            if z[i] == 1:
                z[i] = -1
        else:
            z[i] -= 1
            if 0 <= i+j < len(z):
                z[i+j] = abs(z[i+j])+1
    return od


hits = strict = 0
for l, r in product(product((-1, 0, 1), repeat=3), repeat=2):
    for x, y in product(range(3), repeat=2):
        stacks = [(1, -1, -1), l, r]
        # Require a nonnegative stable certificate using one phantom
        # right jump from the empty site and one compensating return.
        for i, j in product(range(1, 4), repeat=2):
            if l[:i].count(-1) != 1:
                continue
            u = x+1+r[:j].count(-1)-i+l[:i].count(0)
            v = y+l[:i].count(1)-j+r[:j].count(0)
            if u != int(l[i-1] == 0) or v != int(r[j-1] == 0):
                continue
            a = stabilize((0, x, y), stacks)
            assert a is not None and all(f <= g for f, g in zip(a, (1, i, j)))
            hits += 1
            strict += int(a[0] == 0)
assert hits > strict > 0
print("valid certificates", hits, "unused endpoint budget", strict)

# Illustrative arithmetic, without assigning a numerical ARW threshold.
r = 0.7
for gap in (0.04, 0.01, 0.0025):
    z = r-gap
    delta = gap/6
    q = r+2*delta
    I = q*log(q/z)-q+z
    C = 2*sqrt(512/delta)*I
    assert I <= (q-z)**2/(2*z)
    print(f"test gap {gap:.4f}   coefficient / gap^(3/2) {C/gap**1.5:.6f}")
print("physical-time and stack checks passed")
