"""Verify scaling algebra and the conditional interval argument on complete graphs."""
from fractions import Fraction as F
from itertools import permutations
from random import Random

rng = Random(12913)
for d in range(1,6):
    for sigma in (F(1,4), F(1,2), F(3,4)):
        alpha = 2*d+sigma
        M = 1 << (2*int(1/(1-sigma))+3)
        assert (4*M)**float(sigma) / M < 1
        assert (1+2*d/sigma) == alpha/sigma
        assert alpha/2>d
        assert (d/sigma)*(d+sigma) == d*(1+d/sigma)
        assert -alpha+2*d == -sigma
    print("d", d, "crossing and volume exponents verified")
nodes = range(7)
paths = [(0,)+p+(6,) for m in range(6) for p in permutations(range(1,6),m)]
edge = (2,4)
count = 0
for _ in range(20):
    costs = {(i,j):rng.expovariate(abs(i-j)**(-2.5)) for i in nodes for j in nodes if i<j}
    choices = []
    for path in paths:
        edges = list(zip(path,path[1:]))
        if edge in edges:
            choices.append([tuple(sorted(e)) for e in edges])
    base = min(sum(costs[e] for e in route if e != edge) for route in choices)
    for w in (.1, 1., 5., 30.):
        costs[edge] = w
        opt = min(sum(costs[e] for e in route) for route in choices)
        assert abs(opt-(w+base)) < 1.e-10
        count += 1
print("oriented-edge conditional offsets checked",count)
