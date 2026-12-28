"""Exact finite checks at w=1/3 on a 2x2 primal square and its 3x3 dual grid."""
from collections import Counter
from functools import cache
from itertools import combinations, product

# Coordinates in order east then north. Edge sets and vertex sets are bitsets.
V = list(product(range(3), repeat=2))
W, S, N, E = (-1, 0), (0, -1), (0, 1), (1, 0)
mate = {W: S, S: W, N: E, E: N}
edges = [(x, y) for x, y in combinations(V, 2)
         if abs(x[0] - y[0]) + abs(x[1] - y[1]) == 1]
M = len(edges)
ALL = (1 << M) - 1
inc = {x: {} for x in V}
for i, (x, y) in enumerate(edges):
    for u, v in ((x, y), (y, x)):
        inc[u][(v[0]-u[0], v[1]-u[1])] = 1 << i


def bits(mask):
    while mask:
        e = mask & -mask
        yield e
        mask ^= e


def subsets(mask):
    x = mask
    while True:
        yield x
        if not x:
            return
        x = mask & (x - 1)


def analyse(f):
    # Pair occupied edges at each vertex. A trail is traced from its first end.
    odd, delta = 0, f
    paired, terminals = {}, {}
    for i, v in enumerate(V):
        es = inc[v]
        ds = [d for d in es if es[d] & f]
        if len(ds) % 2:
            odd |= 1 << i
        for d in ds:
            e = es[d]
            delta |= es.get(mate[d], 0)
            if len(ds) == 2:
                paired[v, e] = next(es[j] for j in ds if j != d)
            elif mate[d] in ds:
                paired[v, e] = es[mate[d]]
            else:
                terminals[v] = e
    used, arcs = 0, []
    for start, first in terminals.items():
        if first & used:
            continue
        v, e, g = start, first, 0
        while True:
            assert not (e & used)
            used |= e
            g |= e
            x, y = edges[e.bit_length()-1]
            v = y if x == v else x
            if (v, e) not in paired:
                break
            e = paired[v, e]
        assert terminals[v] == e
        arcs.append(g)
    assert 2 * len(arcs) == odd.bit_count()
    return odd, delta, tuple(arcs)


states = [analyse(f) for f in range(ALL+1)]
# Z_H multiplied by 3**M for every H so all ratios are unchanged.
weights = [3**(M-f.bit_count()) for f in range(ALL+1)]


@cache
def partition(h):
    z = Counter()
    for f in subsets(h):
        z[states[f][0]] += weights[f]
    return z


def check_joint():
    observed = Counter()
    for f, (s, _, arcs) in enumerate(states):
        if s & (1 << V.index((1, 1))):
            continue  # physical sources on perimeter only
        for j in range(1, len(arcs)+1):
            for part in combinations(arcs, j):
                observed[s, part] += weights[f]
    count, strict = Counter(), 0
    for (s, part), mass in observed.items():
        h, y, q_num, q_den, cost = ALL, s, 1, 1, 1
        for g in part:
            ends, delta, unique = states[g]
            assert not (g & ~h) and unique == (g,) and ends & y == ends
            h2 = h & ~delta
            q_num *= partition(h2)[0]
            q_den *= partition(h)[0] * 3**g.bit_count()
            cost *= 3**g.bit_count()
            h = h2
            y ^= ends
        assert mass * cost == partition(h)[y]
        assert q_num * cost * partition(ALL)[0] == q_den * partition(h)[0]
        assert mass * q_den <= partition(ALL)[y] * q_num
        strict += mass * q_den < partition(ALL)[y] * q_num
        count[len(part)] += 1
    print("joint specifications by number of arcs", sorted(count.items()))
    print("strict bounds in (3)", strict)


def check_fk():
    # Every D gets a common per-compatible-F factor. Check multiplicities only.
    tests = 0
    for d in range(ALL+1):
        comp = [1 << i for i in range(len(V))]
        for e in bits(d):
            x, y = edges[e.bit_length()-1]
            union = comp[V.index(x)] | comp[V.index(y)]
            comp = [union if c & union else c for c in comp]
        mult = Counter(states[f][0] for f in subsets(d))
        assert mult[0] == 2**(d.bit_count() - len(V) + len(set(comp)))
        for i, j in combinations(range(len(V)), 2):
            assert mult[(1 << i) | (1 << j)] == mult[0] * (comp[i] == comp[j])
            tests += 1
    print("FK endpoint-pair tests", tests)


if __name__ == "__main__":
    check_joint()
    check_fk()
    print("All finite checks passed.")
