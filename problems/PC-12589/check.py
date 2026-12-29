"""Exhaustive matching and threshold tests with exact integer prices."""
from itertools import combinations

def pairings(vertices):
    if not vertices:
        yield ()
        return
    i, *tail = vertices
    for j in tail:
        for rem in pairings([w for w in tail if w != j]):
            yield ((i, j),)+rem

n = 8
edges = list(combinations(range(n), 2))
matchings = list(pairings(range(n)))
original = {e: (7+17*k+11*k*k) % 49+1 for k, e in enumerate(edges)}
def h(e, x):
    i, j = e
    if (i+j) % 3 == 0:
        return min(x, 15)+max(x-31, 0)
    return x + 14*(x > 18) + (x*x//40 if i % 2 else 0)

def value(P, weights):
    return sum(weights[e] for e in P)

def solve(weights):
    return min(matchings, key=lambda P: (value(P, weights), value(P, original), P))

cases = disagreements = 0
for e in edges:
    inc = [P for P in matchings if e in P]
    exc = [P for P in matchings if e not in P]
    sel = []
    for fun in (lambda e, x: x, h):
        weights = {f: fun(f, x) for f, x in original.items()}
        gap = min(value(P, weights) for P in exc) - min(
            value(P, weights)-weights[e] for P in inc)
        B = min(fun(e, 50), max(0, gap))
        saved = original[e]
        weights[e] = fun(e, 50)
        anchor = value(solve(weights), weights)
        flags = []
        for x in range(51):
            original[e] = x
            weights[e] = fun(e, x)
            opt = solve(weights)
            flags.append(e in opt)
            assert anchor-value(opt, weights) == max(0, B-weights[e])
            cases += 1
        original[e] = saved
        assert flags == sorted(flags, reverse=True)
        sel.append(flags)
    diff = sum(a != b for a, b in zip(*sel))
    assert diff == abs(sum(sel[0])-sum(sel[1]))
    disagreements += diff
P = solve(original)
Q = solve({e: h(e, x) for e, x in original.items()})
changed = {v for edge in set(P)^set(Q) for v in edge}
assert len(set(P)^set(Q)) == len(changed)
print("matchings", len(matchings), "anchor tests", cases)
print("threshold disagreements on full grid", disagreements)
print("changed vertices in original configuration", len(changed))
