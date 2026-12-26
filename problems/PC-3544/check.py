"""Exact checks of the projection and finite-pattern perturbation."""
from itertools import product
from fractions import Fraction as Q
from math import prod

envs = list(product((-1, 1), repeat=6))
target = {x: sum(Q(a, 2**i) for i, a in enumerate(x, 1)) for x in envs}


def mean(values):
    entries = list(values)
    return sum(entries, Q(0))/len(entries)


q0 = mean(m*m for m in target.values())
last = -1
for n in range(7):
    cond = {x: mean(target[y] for y in envs if x[:n] == y[:n]) for x in envs}
    bound = mean(2*target[x]*cond[x]-cond[x]**2 for x in envs)
    error = mean((target[x]-cond[x])**2 for x in envs)
    assert q0 == bound+error and bound > last
    last = bound
    print(f"local bits={n} bound={bound} loss={error}")
assert last == q0

# A nonlinear centered-pattern potential need not be a sum of site fields.
predict = [Q(1, 3), -Q(1, 2), Q(1, 5), Q(0), Q(1, 4), Q(1, 7)]
V = {}
for s in envs:
    v = [a-b for a, b in zip(s, predict)]
    V[s] = (sum(v)**2+v[0]*v[2])/sum(a*a for a in v)
subsets = [[i for i in range(6) if mask >> i & 1] for mask in range(64)]
chars = {x: [prod(x[i] for i in A) for A in subsets] for x in envs}
coeff = [mean(V[x]*chars[x][k] for x in envs) for k in range(64)]
assert coeff[-1] and all(sum(a*b for a, b in zip(coeff, chars[s])) == V[s] for s in envs)
print("centered potential: all 64 patterns reconstructed, six-site coefficient nonzero")

# A two-point Gram measure obeys the mean bound but can fail the support bound.
a, b = Q(7, 10), Q(3, 10)
within, across = a*a+b*b, a*a-b*b
assert 0 < across < a*a == (within+across)/2
# Reweight one atom threefold. Pair test probabilities must change.
assert Q(3, 4)**2+Q(1, 4)**2 != Q(1, 2)
print(f"control: inf={across}, mean={a*a}, reweighted diagonal probability=5/8")
