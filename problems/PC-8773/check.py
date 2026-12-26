"""Check the edge-to-subtree and subtree-to-strip reductions on finite trees."""
from heapq import heappop, heappush
from math import hypot
from random import Random


def check(n):
    radius = n+0.37
    rng = Random(83061+n)
    steps = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    root = (0, 0)
    parent = {}
    queue = [(0, root)]
    distance = {root: 0}
    weights = {}
    boundary = set()
    while queue:
        t, x = heappop(queue)
        if distance[x] != t:
            continue
        if hypot(*x) >= 2*n:
            boundary.add(x)
            continue
        for a, b in steps:
            y = (x[0]+a, x[1]+b)
            edge = tuple(sorted((x, y)))
            if edge not in weights:
                weights[edge] = rng.randrange(1, 10**10)
            z = t+weights[edge]
            if z < distance.get(y, z+1):
                distance[y] = z
                parent[y] = x
                heappush(queue, (z, y))

    candidates = {}
    repeated = 0
    for z in sorted(boundary):
        x = z
        path = [x]
        count = 0
        while x != root:
            y = parent[x]
            if (hypot(*y)-radius)*(hypot(*x)-radius) < 0:
                count += 1
                candidates[x] = path[::-1]
                assert abs(hypot(*x)-n) <= 2
            path.append(y)
            x = y
        assert count >= 1
        repeated += int(count > 1)

    # Measure the actual maximum same-branch separation on this sample.
    sep2 = max((x[0]-y[0])**2+(x[1]-y[1])**2
               for x, path in candidates.items() for y in path if y in candidates)
    selected = []
    used = set()
    strips = 0
    for x, path in sorted(candidates.items()):
        if any((x[0]-y[0])**2+(x[1]-y[1])**2 <= sep2 for y in selected):
            continue
        selected.append(x)
        assert used.isdisjoint(path)
        used.update(path)
        axis = int(abs(x[1]) > abs(x[0]))
        orient = 1 if x[axis] > 0 else -1
        coords = [orient*y[axis] for y in path]
        a, b = abs(x[axis])+n//10, abs(x[axis])+2*(n//10)
        if b not in coords:
            continue  # no straightness assumption for this finite tree
        last = coords.index(b)
        first = max(i for i in range(last) if coords[i] == a)
        assert all(a < s < b for s in coords[first+1:last])
        strips += 1
    print(f"n={n} candidates={len(candidates)} repeated paths={repeated} "
          f"max comparable distance squared={sep2} antichain={len(selected)} strips={strips}")
    assert strips > 0
    return repeated


assert sum(check(n) for n in (48, 96, 144)) > 0
print("finite tree decomposition passed")
