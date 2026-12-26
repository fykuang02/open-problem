"""Exact finite-group circuit checks. No floating-point group arithmetic."""
from collections import deque
from itertools import permutations, product
from math import isqrt
from random import Random

rng = Random(90891)
G = list(permutations(range(3)))
one = G[0]


def mul(*args):
    z = one
    for x in args:
        z = tuple(z[i] for i in x)
    return z


def inv(x):
    return tuple(x.index(i) for i in range(3))


def sign(x, s):
    return x if s == 1 else inv(x)


for A, C, z, d in product(G, repeat=4):
    y = mul(inv(A), d, A, z)
    h = mul(C, inv(z), y, inv(C))
    assert mul(h, C, inv(y)) == mul(C, inv(z))
    assert mul(A, y) == mul(d, A, z)
    B = mul(C, inv(y), inv(A))
    assert mul(inv(B), h, B) == d
print("S3 local transfer and inverse: 1296 cases")


def test(n, torus):
    m = n if torus else n + 1
    vertices = list(product(range(m), repeat=2))
    faces = [(i, j) for i, j in vertices if torus or (i and j)]
    edges = {}
    for i, j in vertices:
        if torus or i:
            edges['H', i, j] = (i, j), ((i-1) % m, j)
        if torus or j:
            edges['V', i, j] = (i, j), (i, (j-1) % m)
    words = {}
    for i, j in faces:
        words[i, j] = [(('H', i, j), 1), (('V', (i-1) % m, j), 1),
                       (('H', i, (j-1) % m), -1), (('V', i, j), -1)]
    root = (0, 0)
    if torus:
        p0 = (0, 0)
        tree = {a for a in edges if (a[0] == 'V' and a[2] != 0)
                or (a[0] == 'H' and a[2] == 0 and a[1] != 0)}
        handles = {('H', 0, 0), ('V', 0, 0)}
        rim = set()
        boundary = set()
    else:
        p0 = (1, 1)
        handles = set()
        rim = {a for a in edges if (a[0] == 'V' and a[1] in (0, n))
               or (a[0] == 'H' and a[2] in (0, n))}
        boundary = {v for a in rim for v in edges[a]}
        tree = (rim - {('H', 1, 0)}) | {
            ('V', i, j) for i, j in vertices if 0 < i < n and 0 < j < n}
    assert len(tree) == len(vertices) - 1
    chords = set(edges) - rim - handles - tree
    adj = {v: [] for v in vertices}
    for a in sorted(tree):
        u, v = edges[a]
        adj[u].append((v, a, 1))
        adj[v].append((u, a, -1))
    crossings = {a: [] for a in chords | handles}
    for p in faces:
        for a, s in words[p]:
            if a in crossings:
                crossings[a].append(p)
    assert all(p0 in crossings[a] for a in handles)
    levels = [p0]
    up = {}
    for p in levels:
        for a, s in words[p]:
            if a in chords:
                q, = set(crossings[a]) - {p}
                if q not in levels:
                    j = next(i for i, (b, _) in enumerate(words[q]) if a == b)
                    words[q] = words[q][j+1:] + words[q][:j+1]
                    up[q] = p
                    levels.append(q)
    assert len(levels) == len(faces) == len(chords) + 1

    def dressed(g):
        t = {root: one}
        queue = deque([root])
        while queue:
            v = queue.popleft()
            for w, a, s in adj[v]:
                if w not in t:
                    t[w] = mul(t[v], sign(g[a], s))
                    queue.append(w)
        k = {a: mul(t[u], g[a], inv(t[v])) for a, (u, v) in edges.items()}
        assert all(k[a] == one for a in tree)
        return t, k

    def read(w, k):
        return mul(*(sign(k[a], s) for a, s in w))

    def curv(k):
        return {p: read(words[p], k) for p in levels[1:]}

    def prefix(p, a, k):
        j = next(j for j, (b, _) in enumerate(words[p]) if b == a)
        return read(words[p][:j], k)

    def write(g, a, h):
        t, k = dressed(g)
        u, v = edges[a]
        g[a] = mul(inv(t[u]), h, t[v])
        k[a] = h
        assert (t, k) == dressed(g)

    def transfer(g, choice, delta):
        t, k = dressed(g)
        goal = curv(k)
        if choice in handles:
            a = choice
            p, = set(crossings[a]) - {p0}
            s = next(s for b, s in words[p] if b == a)
            C = prefix(p, a, k)
            old = k[a]
            write(g, a, mul(delta, old))
            k = dressed(g)[1]
            d = mul(C, sign(old, s), inv(sign(k[a], s)), inv(C))
            init = p, a, s
        else:
            p = choice
            d = delta
            goal[p] = mul(delta, goal[p])
        path = []
        while p != p0:
            path.append(p)
            a, s = words[p][-1]
            A = read(words[p][:-1], k)
            C = prefix(up[p], a, k)
            z = sign(k[a], s)
            y = mul(inv(A), d, A, z)
            d = mul(C, inv(z), y, inv(C))
            write(g, a, sign(y, s))
            k = dressed(g)[1]
            p = up[p]
            actual = curv(k)
            assert all(actual[q] == goal[q] for q in goal if q != p)
            if p != p0:
                assert mul(d, actual[p]) == goal[p]
        for p in reversed(path):
            a, s = words[p][-1]
            A = read(words[p][:-1], k)
            C = prefix(up[p], a, k)
            B = mul(C, inv(sign(k[a], s)), inv(A))
            d = mul(inv(B), d, B)
        if choice in handles:
            p, a, s = init
            old = mul(inv(delta), k[a])
            C = prefix(p, a, k)
            assert d == mul(C, sign(old, s), inv(sign(k[a], s)), inv(C))
        else:
            assert d == delta
        assert dressed(g)[0] == t and curv(k) == goal
        return g

    def gauge(g, v, h):
        return {a: mul(h if u == v else one, g[a], inv(h) if w == v else one)
                for a, (u, w) in edges.items()}

    count = 0
    for _ in range(2):
        g = {a: rng.choice(G) for a in edges}
        t, k = dressed(g)
        if not torus:
            changed = {a: rng.choice(G) if a in rim else g[a] for a in edges}
            new = dressed(changed)[0]
            for a, (u, v) in edges.items():
                if a in rim:
                    continue
                if u in boundary:
                    changed[a] = mul(inv(new[u]), t[u], changed[a])
                if v in boundary:
                    changed[a] = mul(changed[a], inv(t[v]), new[v])
            t2, k2 = dressed(changed)
            assert all(t[v] == t2[v] for v in vertices if v not in boundary)
            assert curv(k2) == curv(k)
        for choice, delta in product(levels[1:] + sorted(handles), G):
            v, h = rng.choice(vertices[1:]), rng.choice(G)
            left = transfer(gauge(g, v, h), choice, delta)
            right = gauge(transfer(g.copy(), choice, delta), v, h)
            assert left == right
            count += 1
    print("torus" if torus else "box", n, "updates and gauge tests", count)


for n in (2, 3, 5):
    test(n, True)
    test(n, False)

for M in (16, 201):
    for L in range(100*M + 1, 150*M, 7):
        w = isqrt(M*L)
        starts = list(range((L+2)//3, L//2+1, 3*w))
        assert len(starts)*24*w >= L
        assert all(3*(a+w) <= 2*L for a in starts)
        assert all(x+w+1 < y-1 for x, y in zip(starts, starts[1:]))
        assert 3*max(starts[-1]+w, L-starts[0]) <= 2*L
print("split geometry and enlarged overlap checks passed")
