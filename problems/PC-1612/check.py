"""Small finite tests of the discretization and dilution step, d=1, s=1/2."""
from itertools import combinations
from math import sqrt
import random

rng = random.Random(1612)
centres = [i+.5 for i in range(8)]
states = [(x,) for x in range(8)] + list(combinations(range(8), 2))
states = [S for S in states if len(S) == 1 or S[1]-S[0] >= 3]
p = 1.5


def quotient(P):
    m = [sum(w for w, S in zip(P, states) if i in S) for i in range(8)]
    k = lambda i, j: 1/sqrt(max(3, abs(centres[i]-centres[j])))
    D = sum(x*y*k(i, j) for i, x in enumerate(m) for j, y in enumerate(m))
    W = sum(w*k(*S) for w, S in zip(P, states) if len(S) == 2)
    return (D/2-W)/sum(x**p for x in m)


for case in range(100):
    x = [rng.random() for _ in states]
    P = [w/sum(x) for w in x]
    assert quotient(P) > quotient([w*.93 for w in P])
    den = 257
    ns = [int(w*den) for w in P]
    for i in range(den-sum(ns)):
        ns[i] += 1
    Q = [n/den for n in ns]
    err = sum(abs(x-y) for x, y in zip(P, Q))
    assert err <= 2*len(states)/den
    assert abs(quotient(P)-quotient(Q)) <= 3**(-.5)*(8*sqrt(8)+1.5*8*8)*err
print('dilution and simplex rounding: 100 tests with', len(states), 'states')
for d in range(1, 9):
    for s in (d/100, d/2, d*.99):
        H = 2*d+3
        assert H-2*s-1 > 2
        assert s*(d-s)/(d+s) > 0
        assert s*(3+H)-d*(H+3)-4 < -4
print('mesh, singular and rounding error exponents: OK')
