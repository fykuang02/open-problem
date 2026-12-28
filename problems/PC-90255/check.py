"""Exact conditional simple-cycle counts on small lifts."""
from itertools import permutations, product
from collections import Counter
from math import factorial
from fractions import Fraction as F


def cycles(edges, n, limit):
    inc = [[] for _ in range(n)]
    for e, (i, j) in enumerate(edges):
        inc[i].append((e, j))
        inc[j].append((e, i))
    found = {}

    def grow(root, u, used, sites):
        for e, v in inc[u]:
            if e in used:
                continue
            new = used | {e}
            if v == root:
                key = tuple(sorted((f, *edges[f]) for f in new))
                found[key] = frozenset(sites)
            elif v > root and v not in sites and len(new) < limit:
                grow(root, v, new, sites | {v})
    for i in range(n):
        grow(i, i, set(), {i})
    return found


def test(base, N, K):
    n = (max(max(e) for e in base) + 1)*N
    count = factorial(N)**len(base)
    times = Counter()
    dis = Counter()
    hit = Counter()
    first = second = 0
    for shifts in product(permutations(range(N)), repeat=len(base)):
        edges = [(u*N+i, v*N+s[i]) for (u, v), s in zip(base, shifts)
                 for i in range(N)]
        family = cycles(edges, n, K)
        weight = {cycle: 3**(K-len(cycle)) for cycle in family}
        val = sum(weight.values())
        first += val
        second += val*val
        for c in family:
            times[c] += 1
            for d in family:
                if c != d:
                    if family[c].isdisjoint(family[d]):
                        dis[c] += weight[d]
                    else:
                        hit[c] += weight[d]
    assert all(dis[c]*count <= times[c]*first for c in times)
    assert sum(3**(K-len(c))*(dis[c]+hit[c]+times[c]*3**(K-len(c)))
               for c in times) == second
    mu = F(first, count * 3**K)
    variance = F(second, count * 3**(2*K))-mu**2
    print("N", N, "lifts", count, "cycle events", len(times),
          "mean", mu, "variance", variance)


if __name__ == "__main__":
    test([(0, 0)]*2, 4, 3)
    test([(0, 1)]*4, 3, 4)
    test([(0, 0), (0, 1), (0, 1), (1, 1)], 3, 3)
