"""Direct absorption equations for small wired ARW boxes, with exact arithmetic."""
from fractions import Fraction as Q
from itertools import product
from math import comb
from sympy import MutableSparseMatrix, Rational


def trial(d, length, lam):
    sites = list(product(range(length), repeat=d))
    n = len(sites)
    neighbors = [[sites.index(y) for y in sites if sum(abs(t-s) for t, s in zip(x, y)) == 1]
                 for x in sites]
    # The whole boundary is homogeneous in each test.
    boundary = [i for i in range(n) if len(neighbors[i]) < 2*d]
    k, = {2*d-len(neighbors[i]) for i in boundary}
    p = lam/(lam+1)
    theta = lam/(lam+Q(k, 2*d))

    # -1 means sleeping. A deterministic legal schedule takes the first active site.
    states = [(1,)*n]
    ids = {states[0]: 0}
    rows = {}
    exits = {}
    for i, state in enumerate(states):
        rows[i, i] = 1
        x = next((j for j, s in enumerate(state) if s > 0), None)
        if x is None:
            exits[i] = (state.count(-1), sum(state[j] == -1 for j in boundary))
            continue
        for dest in [-1] + neighbors[x] + [None]* (2*d-len(neighbors[x])):
            a = list(state)
            if dest == -1:
                if a[x] == 1:
                    a[x] = -1
                prob = p
            else:
                a[x] -= 1
                if dest is not None:
                    a[dest] = abs(a[dest])+1
                prob = (1-p)/(2*d)
            nxt = tuple(a)
            if nxt not in ids:
                ids[nxt] = len(states)
                states.append(nxt)
            key = i, ids[nxt]
            rows[key] = rows.get(key, 0) - Rational(prob.numerator, prob.denominator)
    size = len(states)
    # Expected visits from the filled initial state, including the absorption step.
    mat = MutableSparseMatrix(size, size, rows)
    rhs = MutableSparseMatrix(size, 1, {(0, 0): 1})
    visits = mat.T.inv(method="DM") * rhs
    law = {}
    latent = {}
    for i, (s, b) in exits.items():
        weight = Q(visits[i])
        law[s] = law.get(s, 0)+weight
        # Invert the boundary substitution y -> 1-theta+theta*y conditional
        # on the non-boundary count, without assuming a latent construction.
        for m in range(b+1):
            key = (s-b, m)
            latent[key] = latent.get(key, 0)+weight*comb(b, m)*(theta-1)**(b-m)/theta**b
    assert sum(law.values()) == sum(latent.values()) == 1
    assert min(latent.values()) >= 0
    em = sum(m*w for (_, m), w in latent.items())
    assert em*theta >= p*len(boundary)
    mean = sum(x*w for x, w in law.items())
    var = sum((x-mean)**2*w for x, w in law.items())
    noise = em*theta*(1-theta)
    assert var == noise + sum((u+m*theta-mean)**2*w for (u, m), w in latent.items())
    print(f"d={d} L={length} lambda={lam} states={size} theta={theta}")
    print(f"  E[M]={em}, conditional noise={noise}, total variance={var}")
    print("  de-thinned law (outside count, M, probability):",
          " ".join(f"({u},{m},{w})" for (u, m), w in sorted(latent.items()) if w))


for dim, side in [(1, 3), (2, 2)]:
    trial(dim, side, Q(2, 3))
