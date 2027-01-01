"""Exact switching on K3,3 with K_e=log(2) or log(3). No current cutoff."""
from collections import Counter, defaultdict
from itertools import product

edges = list(product(range(3), range(3, 6)))
N = defaultdict(Counter)
for state in product(range(3), repeat=len(edges)):
    # Absent / positive even / odd, times 2r where K=log(r).
    src = mask = 0
    weight = 1
    for e, (i, j) in enumerate(edges):
        r = 3 if e == 0 else 2
        weight *= (2*r, (r-1)**2, r*r-1)[state[e]]
        if state[e]:
            mask |= 1 << e
        if state[e] == 2:
            src ^= (1 << i) | (1 << j)
    N[src][mask] += weight


def relations(mask):
    labels = list(range(6))
    for e, (i, j) in enumerate(edges):
        if mask >> e & 1:
            a, b = labels[i], labels[j]
            labels = [a if v == b else v for v in labels]
    return (labels[0] == labels[1], labels[0] == labels[2], labels[1] == labels[2])


connect = [relations(k) for k in range(1 << len(edges))]


def mass(s, t):
    out = Counter()
    for n, wn in N[s].items():
        for m, wm in N[t].items():
            out[connect[n | m]] += wn*wm
    return out


x, y, u = 1, 2, 4
for A in (8, 8+16+32):
    P, Q = mass(x+A, y+u), mass(y+A, x+u)
    B = mass(x+y+u+A, 0)
    observed = set(P) | set(Q) | set(B)
    assert sum(P.values()) != sum(Q.values())
    for k in observed:
        xy, xu, yu = k
        if xy:
            assert P[k] == Q[k]
        else:
            assert P[k] == B[k]*int(yu)
            assert Q[k] == B[k]*int(xu)
    a = sum(w for k, w in N[x+y+u+A].items() if connect[k][1] or connect[k][2])
    assert a*sum(N[0].values()) <= sum(P.values()) + sum(Q.values())
    assert sum(B.values())*sum(N[y+u].values())**2 <= sum(P.values())*sum(N[0].values())**2
    if A == 56:
        assert any(connect[n] == (False, False, False) for n in N[x+y+u+A])
    print("external sources", A.bit_count(), "switching and mass bounds passed")
