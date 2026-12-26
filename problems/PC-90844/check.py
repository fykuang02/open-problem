"""Finite diagnostics for transverse matrix elements and two-cut charges."""
from collections import Counter
from itertools import combinations, product
from random import Random
import numpy as np


def amplitudes():
    # K_4,4 has 16 edges, two holes and reduced determinants of order 7.
    b = np.zeros((7, 16))
    edges = list(product(range(4), range(4, 8)))
    for i, (x, y) in enumerate(edges):
        b[x, i] = 1
        if y < 7:
            b[y, i] = 1
    minors = {}
    for tree in combinations(range(16), 7):
        d = np.linalg.det(b[:, tree])
        assert abs(d - round(d)) < 1e-9
        if round(d):
            minors[sum(1 << i for i in tree)] = int(round(d))
    states = {}
    for t in minors:
        unused = [i for i in range(16) if not t >> i & 1]
        for holes in combinations(unused, 2):
            d = 65535 ^ t ^ sum(1 << i for i in holes)
            if d not in minors:
                continue
            inversions = sum((t >> (i + 1)).bit_count() for i in unused if d >> i & 1)
            states[t, d] = minors[t] * minors[d] * (-1)**inversions
    assert len(states) == 57600
    for e, f in [(0, 1), (0, 5)]:
        z = xy = exchanges = 0
        mask = (1 << e) | (1 << f)
        for (t, d), a in states.items():
            z += ((t >> e & 1) - (d >> e & 1)) * ((t >> f & 1) - (d >> f & 1))
            if t >> e & 1 and d >> f & 1:
                c = states.get((t ^ mask, d ^ mask), 0)
                exchanges += abs(c)
                xy += a*c
        assert z == 2*xy and abs(xy) <= exchanges
        print('K4,4', e, f, 'pairs', len(states), 'sum_ss', z,
              'signed_transverse', xy, 'unsigned', exchanges)


def graph(edges):
    adj = {}
    for u, v in edges:
        adj.setdefault(u, set()).add(v)
        adj.setdefault(v, set()).add(u)
    return adj


def edge(u, v):
    return min(u, v), max(u, v)


def search(adj, start, cut=()):
    parent = {start: None}
    todo = [start]
    dist = {start: 0}
    while todo:
        u = todo.pop()
        for v in adj.get(u, ()):
            if v not in parent and edge(u, v) not in cut:
                dist[v] = dist[u]+1
                parent[v] = u
                todo.append(v)
    return parent, max(dist.values())


def path(adj, f):
    parent, _ = search(adj, f[0])
    v = f[1]
    nodes = [v]
    while v != f[0]:
        v = parent[v]
        nodes.append(v)
    return nodes


def torus(L):
    # Start with horizontal paths joined by one vertical spine.
    # The complementary vertical paths are joined by the removed row edges.
    N = L*L
    H = [edge(x, x-x%L+(x+1)%L) for x in range(N)]
    V = [edge(x, (x+L)%N) for x in range(N)]
    # Break row y between columns y and y+1. The removed horizontals
    # join successive intact columns after deleting one vertical per column.
    t = set(H)-{H[i*L+i] for i in range(L)}
    t.update(V[i*L+i] for i in range(L-1))
    d = set(H+V)-t-{H[-1], V[-1]}
    assert len(t) == len(d) == N-1
    assert len(search(graph(t), 0)[0]) == len(search(graph(d), 0)[0]) == N
    rng = Random(82)
    total = Counter()
    for step in range(4):
        adj, other = graph(t), graph(d)
        proposals = []
        for f in sorted(d):
            nodes = path(adj, f)
            for a, b in zip(nodes, nodes[1:]):
                e = edge(a, b)
                side = search(other, f[0], (f,))[0]
                if (a in side) != (b in side):
                    proposals.append((e, f))
        for h in [1, 2, 3]:
            core = {g for g in t if all(search(adj, u, (g,))[1] >= h for u in g)}
            k = graph(core)
            chains = sum(len(nb) != 2 for nb in k.values()) - 1 if k else 0
            assert chains*(h+1) <= 2*N
            for j in range(1, h+1):
                for e, f in proposals:
                    if e not in H:
                        continue
                    x = H.index(e)
                    nodes = path(adj, f)
                    i = nodes.index(x)
                    if i == 0 or nodes[i-1] not in e:
                        nodes.reverse()
                        i = nodes.index(x)
                    if min(i-1, len(nodes)-1-i) < 2*h:
                        continue
                    g = edge(nodes[i+j-1], nodes[i+j])
                    assert e in core and g in core
                    mid = set(search(adj, x, (e, g))[0])
                    swapped = graph(t-{e} | {f})
                    assert mid == set(search(swapped, x, (g,))[0])
                    total['cuts'] += 1
                    if any(len(k[v]) != 2 for v in nodes[i:i+j]):
                        total['branched'] += 1
                # Here multiple f per e are included, so test the unweighted
                # chain inequalities independently with one arm per edge.
                incidence = Counter()
                bad = set()
                for e in core:
                    for x in e:
                        prev, curr = e[0]+e[1]-x, x
                        for _ in range(j):
                            if len(k[curr]) != 2:
                                bad.add(e)
                                break
                            nxt, = k[curr]-{prev}
                            prev, curr = curr, nxt
                        else:
                            g = edge(prev, curr)
                            incidence.update(set(search(adj, x, (e, g))[0]))
                assert max(incidence.values(), default=0) <= 2*j
                assert len(bad)*(h+1) <= 4*j*N
                total['chains'] += 1
        e, f = rng.choice(proposals)
        t, d = t-{e} | {f}, d-{f} | {e}
    assert total['cuts'] and total['branched']
    print('torus', L, 'two-cut identities', total['cuts'], 'through branch',
          total['branched'], 'chain tests', total['chains'])


amplitudes()
for L in [8, 12]:
    torus(L)
