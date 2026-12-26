"""Check the plaquette encoding and conditional FK rank estimate on a cube."""
from itertools import product, combinations

vertices = list(product((0, 1), repeat=3))
edges = [(i, j) for i, j in combinations(range(8), 2)
         if sum(a != b for a, b in zip(vertices[i], vertices[j])) == 1]
horizontal = {k for k, (a, b) in enumerate(edges) if vertices[a][2] == vertices[b][2]}
faces = [set(k for k, (a, b) in enumerate(edges)
             if vertices[a][i] == vertices[b][i] == x)
         for i, x in product(range(3), range(2))]
assert len(edges) == 12 and all(len(f) == 4 for f in faces)


def components(bonds):
    labels = list(range(8))
    for e in bonds:
        x, y = edges[e]
        a, b = labels[x], labels[y]
        labels = [a if v == b else v for v in labels]
    return len(set(labels))


def encode(cut):
    roots, code, tests, seen = [], [], [], set()
    while seen != cut:
        start = min(cut-seen)
        roots.append(start)
        seen.add(start)
        queue = [start]
        for x in queue:
            for f in faces:
                if x not in f:
                    continue
                new = f & cut
                assert len(new) in (2, 4)
                default = x not in horizontal and not (new & horizontal)
                code.append(None if default else tuple(sorted(new)))
                if default:
                    assert new == f-horizontal
                for y in sorted(new-seen):
                    queue.append(y)
                    seen.add(y)
                    if default:
                        tests.append(f-new)
    assert sum(z is not None for z in code) <= 16*len(cut & horizontal)
    return (tuple(roots), tuple(code)), tests


mapping = {}
cases = 0
for coloring in range(1, 128):
    cut = {i for i, (x, y) in enumerate(edges)
           if ((coloring >> x) ^ (coloring >> y)) & 1}
    code, tests = encode(cut)
    assert code not in mapping
    mapping[code] = cut
    ordinary = sorted(set(range(12))-cut)
    for mask in range(2**len(ordinary)):
        opened = {x for j, x in enumerate(ordinary) if mask & (1 << j)}
        rank = components(opened)-components(opened | cut)
        # Success on a tree attachment saves one unit of possible rank.
        good = sum(t <= opened for t in tests)
        assert rank <= len(cut)-good
        cases += 1
print("distinct nonempty cube cuts", len(mapping))
print("external bond assignments with checked rank", cases)
print("plaquette parity, default reconstruction and rank checks passed")
