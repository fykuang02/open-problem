"""Small exact checks. Python standard library, assertions enabled."""
from collections import defaultdict


def edge(a, b):
    assert a != b
    return (a, b) if a < b else (b, a)


def matchings(edges):
    adj = defaultdict(set)
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)

    def rec(free, used):
        if not free:
            yield frozenset(used)
            return
        x = min(free, key=lambda v: (len(adj[v] & free), v))
        for y in sorted(adj[x] & free):
            yield from rec(free - {x, y}, used + [edge(x, y)])
    ans = list(rec(set(adj), []))
    assert set().union(*ans) == set(edges)
    return ans


def moves(states, limit):
    base = sorted(set().union(*states))
    mask = {e: 1 << i for i, e in enumerate(base)}
    bits = [sum(mask[e] for e in state) for state in states]
    adjacent = defaultdict(int)
    for (a, b), z in mask.items():
        adjacent[a] |= z
        adjacent[b] |= z
    joins = [adjacent[a] | adjacent[b] for a, b in base]
    for i, x in enumerate(bits):
        for j in range(i):
            diff = x ^ bits[j]
            if diff.bit_count() > limit:
                continue
            todo = diff & -diff
            seen = todo
            while todo:
                bit = todo & -todo
                todo ^= bit
                new = joins[bit.bit_length()-1] & diff & ~seen
                todo |= new
                seen |= new
            if seen == diff:
                yield i, j, diff.bit_count()


def graph(n, steps, k):
    g = [set() for _ in range(n)]
    for i, j, cost in steps:
        if cost <= k:
            g[i].add(j)
            g[j].add(i)
    return g


def components(g):
    left = set(range(len(g)))
    sizes = []
    while left:
        q = [left.pop()]
        for v in q:
            new = g[v] & left
            left.difference_update(new)
            q.extend(new)
        sizes.append(len(q))
    return sorted(sizes)


def threshold(title, edges, k):
    states = matchings(edges)
    steps = list(moves(states, k))
    g = graph(len(states), steps, k)
    before = components(graph(len(states), steps, k - 2))
    assert len(before) > 1 and components(g) == [len(states)]
    print(title, "states", len(states), "components at", k-2, len(before),
          "threshold", k)
    return states, g, steps


def wheel(m, cols, r):
    e = set()
    for x in range(m):
        e.add(edge(2*x, 2*x+1))
        if x:
            for y in range(2):
                e.add(edge(2*x+y, 2*x+y-2))
    n = 2*m
    for x in cols:
        p = 2*x + x % 2
        for j in range(2*r):
            e.update((edge(p, n+j), edge(n+j, n+(j+1) % (2*r))))
        for j, v in enumerate([p ^ 1, p + 2]):
            e.remove(edge(p, v))
            e.add(edge(n+j, v))
        n += 2*r
    k = max(4+2*len(set(cols) & {x, x+1}) for x in range(m-1))
    threshold(("wheel", m, cols, r), e, k)


def fan(d, f):
    e = set()
    n = f//2
    for w in range(f//2):
        path = list(range(n, n+d-1))
        n += d-1
        tree = list(zip(path, path[1:]))
        for end, white in [(path[0], w), (path[-1], (w+1) % (f//2))]:
            for _ in range(2):
                e.add(edge(white, n))
                tree.append((end, n))
                n += 1
        for a, b in tree:
            rim = [a, n, n+1, b]
            e.update(edge(x, y) for x, y in zip(rim, rim[1:]))
            e.update(edge(x, n+2) for x in rim)
            n += 3
    threshold(("fan", d, f), e, (d+1)*f)


def prism(r):
    # Make one primal vertex per region of the drawn dual.
    if r == 2:
        dest = [1]*4
    else:
        last = r-1
        dest = [1]*3 + list(range(2, last)) + [last]*3 + list(range(last-1, 1, -1))
    dual = defaultdict(list)
    for j in range(2*r):
        a, b = -1-j, -1-(j+1) % (2*r)
        l, h = dest[j], dest[(j+1) % (2*r)]
        for v, border in [(2*j, [0, a, b]), (2*j+1, [a, b, h, l])]:
            for x, y in zip(border, border[1:]+border[:1]):
                if x != y:
                    dual[edge(x, y)].append(v)
    edges = set()
    refs = []
    n = 4*r
    for (a, b), vertices in sorted(dual.items()):
        x, y = vertices
        if a < 0 and a % 2 == 0 and b in (0, a+1):
            if b == 0:
                refs.append(edge(x, n))
            z = [x, n, n+1, n+2, n+3, y]
            n += 4
            edges.update(edge(i, j) for i, j in zip(z, z[1:]))
        else:
            edges.add(edge(x, y))
    assert len(edges) == len(dual) + 8*r
    states, _, steps = threshold(("prism", r), edges, 12)
    labels = [tuple(int(e in m) for e in refs) for m in states]
    assert len(set(labels)) == 2**r
    assert len(components(graph(len(states), steps, 10))) == 2
    for omit in range(r+1):
        def key(t):
            vals = (0,) + t
            z = vals[:omit] + vals[omit+1:]
            return tuple(v-z[0] for v in z)
        ids = {y: i for i, y in enumerate(sorted(set(map(key, labels))))}
        a = [ids[key(t)] for t in labels]
        q = graph(len(ids), ((a[i], a[j], k) for i, j, k in steps), 10)
        assert len(components(q)) == 1


def diamond():
    # H_{3,2}, with a single additional diameter of its inner ring
    base = {edge(i+j, i+(j+1) % 6) for j in range(6) for i in (0, 6)}
    base.update((i, i+6) for i in range(6))
    base.add((6, 9))
    verts = sorted(base)
    e = set()
    for i, pair in enumerate(verts):
        u = 12 + 2*i
        e.add((u, u+1))
        e.update((v, z) for v in pair for z in (u, u+1))
    states, g, _ = threshold("diamond (3,2)", e, 12)
    core = matchings(base)
    assert len(states) == 64*len(core)
    proj = [frozenset(verts[i] for i in range(len(verts))
                     if (12+2*i, 13+2*i) not in m) for m in states]
    h = graph(len(core), moves(core, 4), 4)
    for i, neigh in enumerate(g):
        count = defaultdict(int)
        for j in neigh:
            count[proj[j]] += 1
        assert count.pop(proj[i]) == 6
        assert count == {core[j]: 4 for j in h[core.index(proj[i])]}
    # Exact diameter by all-source bitset breadth-first search.
    masks = [sum(1 << j for j in row) for row in g]
    full = (1 << len(g))-1
    diameter = 0
    for i in range(len(g)):
        ball = frontier = 1 << i
        dist = 0
        while ball != full:
            assert frontier
            reach = 0
            while frontier:
                bit = frontier & -frontier
                frontier ^= bit
                reach |= masks[bit.bit_length()-1]
            frontier = reach & ~ball
            ball |= frontier
            dist += 1
        diameter = max(dist, diameter)
    assert diameter == 10
    print("diamond (3,2) diameter", diameter, "projected square rate", 4)


if __name__ == "__main__":
    assert __debug__
    wheel(3, [1], 5)
    wheel(4, [1, 2], 5)
    wheel(5, [1, 3], 4)
    fan(2, 4)
    fan(3, 4)
    for r in range(2, 7):
        prism(r)
    diamond()
    print("all checks passed")
