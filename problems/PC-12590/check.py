"""Enumerate all small weighted matchings directly."""
from itertools import combinations, product

def solve(edges, weights):
    output = []
    def visit(j, used, cost, size):
        if j == len(edges):
            output.append((cost, size))
            return
        visit(j+1, used, cost, size)
        i, k = edges[j]
        if weights[j] and i not in used and k not in used:
            visit(j+1, used | {i, k}, cost+weights[j], size+1)
    visit(0, set(), 0, 0)
    best = max(output)[0]
    sizes = [s for v, s in output if v == best]
    return best, min(sizes), max(sizes)

path = [(0,1),(1,2),(2,3)]
data = [(0,0,0),(0,1,0),(0,2,0),(1,2,1)]
vectors = [solve(path, w) for w in data]
assert vectors == [(0,0,0),(1,1,1),(2,1,1),(2,1,2)]
(_, (a,b,c), (d,e,f), (g,h,i)) = vectors
det = a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
assert abs(det) == 1
print("path vectors", vectors, "determinant", det)
edges = list(combinations(range(4), 2))
results = {w: solve(edges, w) for w in product(range(3), repeat=len(edges))}
tests = 0
for w, values in results.items():
    for j, x in enumerate(w):
        if not x:
            continue
        old = results[w[:j]+(0,)+w[j+1:]]
        assert 0 <= values[0]-old[0] <= x
        assert max(abs(values[k]-old[k]) for k in (1,2)) <= 1
        tests += 1
print("configurations", len(results), "edge deletions", tests)
print("configurations with cardinality ties", sum(v[1]<v[2] for v in results.values()))
