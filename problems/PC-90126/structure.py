"""Exact independent small checks for the row, cap, polygon and endpoint arguments."""
from itertools import product, permutations
from collections import Counter, defaultdict

colors = range(3)


def rotation(s, step=1):
    j = step % len(s)
    return s[j:] + s[:j]


def rows(s):
    """Choose all incoming east edges at once, then force stay and north."""
    for h in product(*[tuple(j for j in colors if j != i) for i in s]):
        f = tuple(3 - x - y for x, y in zip(s, h))
        out = rotation(h)
        if any(x == y for x, y in zip(f, out)):
            continue
        t = tuple(3 - x - y for x, y in zip(f, out))
        assert sorted(s) == sorted(t)
        yield h, f, t


def caps(s, h, f, t):
    """Keep 0,1. Use disjoint nodes for incoming north, white, black, outgoing."""
    w = len(s)
    graph = defaultdict(list)

    def edge(x, y, a):
        if a != 2:
            graph[x].append(y)
            graph[y].append(x)

    for i in range(w):
        edge(i, w+i, s[i])
        edge(w+i, 2*w+i, f[i])
        edge(2*w+(i-1) % w, w+i, h[i])
        edge(2*w+i, 3*w+i, t[i])
    ans = set()
    for i in range(w):
        if s[i] == 2:
            continue
        last, j = i, w+i
        while w <= j < 3*w:
            x, y = graph[j]
            last, j = j, x if x != last else y
        if j < w:
            assert s[i] != s[j]
            ans.add(frozenset([i, j]))
        else:
            assert s[i] == t[j-3*w]
    return frozenset(ans)


def polygon(states, b):
    """Check the exact support function in facet and adjacent-facet directions."""
    w = sum(b)
    # y is the mean seam label. A valid inequality is c.y <= rhs.
    normals = {}
    for i, j, k in permutations(colors):
        c = [0, 0, 0]
        c[j] = w-b[i]
        c[i] = b[j]-w
        normals[i, j] = (tuple(c), b[k])
    tests = list(normals.values())
    for i in colors:
        j, k = (i+1) % 3, (i+2) % 3
        c, a = normals[i, j]
        f, d = normals[i, k]
        for sign in (1, -1):
            tests.append((tuple(sign*(r+s) for r, s in zip(c, f)), a+d))
    edges = [(s, t, h[0]) for s in states for h, _, t in states[s]]
    for c, rhs in tests:
        val = dict.fromkeys(states, 0)
        for _ in range(len(states)):
            changed = False
            for s, t, y in edges:
                v = val[s] + c[y] - rhs
                if v > val[t]:
                    val[t] = v
                    changed = True
            if not changed:
                break
        assert all(val[t] >= val[s]+c[y]-rhs for s, t, y in edges)
        # A directed cycle of tight edges realizes equality.
        live = set(states)
        while live:
            keep = {s for s, t, y in edges if t in live and
                    val[t] == val[s]+c[y]-rhs}
            if keep == live:
                break
            live = keep
        assert live


def check_width(w):
    words = {s: set(rows(s)) for s in product(colors, repeat=w) if len(set(s)) == 3}
    sectors = defaultdict(dict)
    tested = 0
    for s, ways in words.items():
        b = tuple(s.count(i) for i in colors)
        sectors[b][s] = ways
        by_record = Counter()
        found = set()
        for h, f, t in ways:
            assert (f, rotation(h), rotation(s)) in words[t]
            for i in colors:
                moment = sum(l*((t[l] == i)-(s[l] == i)) for l in range(w))
                assert moment == h.count(i)-w*(h[0] == i)
                for typ, arr in enumerate((t, h, f)):
                    sites = tuple(l for l, a in enumerate(arr) if a == i)
                    by_record[i, typ, sites] += 1
            cap = caps(s, h, f, t)
            assert len(cap) <= min(b[2], h.count(2), f.count(2))
            if len(cap) == 1:
                found.add(next(iter(cap)))
        assert all(n <= 2**len(k[2]) for k, n in by_record.items())
        active = [i for i, a in enumerate(s) if a != 2]
        for i, j in zip(active, active[1:]+active[:1]):
            if s[i] != s[j] and (j-i-1) % w < b[2]:
                assert frozenset([i, j]) in found
                tested += 1
        for i in range(w-1):
            if s[i] == s[i+1]:
                continue
            u = s[:i]+s[i:i+2][::-1]+s[i+2:]
            other = {(h[0], t) for h, f, t in words[u]}
            assert any((h[0], t) in other for h, f, t in ways)
        for c in range(w):
            t = rotation(s, -c)
            for i in colors:
                moment = sum(l*((t[l] == i)-(s[l] == i)) for l in range(w))
                assert moment == c*b[i]-w*t[:c].count(i)
    # Permuting colors covers the other content sectors.
    ns = 0
    for b, states in sectors.items():
        if b == tuple(sorted(b)):
            polygon(states, b)
            ns += 1
    print("width", w, "words", len(words), "rows", sum(map(len, words.values())),
          "caps", tested, "polygon sectors", ns)


def endpoint():
    s, h, t = [tuple(map(int, a)) for a in
               ("212021012102010", "000202221211101", "210201021202101")]
    f = tuple(3-x-y for x, y in zip(s, h))
    assert (h, f, t) in set(rows(s)) and t == rotation(s, 8)
    types = list(zip(f, rotation(h), t))
    match = [[e.index(i) for e in types] for i in colors]
    dest = [[(l+(0, 1, -7)[a]) % 15 for l, a in enumerate(row)] for row in match]
    assert all(sorted(x) == list(range(15)) for x in dest)
    seen = set()
    classes = []
    for l in range(15):
        if l in seen:
            continue
        path = []
        while l not in seen:
            seen.add(l)
            path.append(l)
            l = dest[1].index(dest[0][l])
        e, b = (sum((match[0][k] == a)-(match[1][k] == a) for k in path)
                for a in (1, 2))
        assert (e-7*b) % 15 == 0
        classes.append(((e-7*b)//15, b))
        print("quotient", path, classes[-1])
    assert sorted(classes) == [(-1, 2)]*2+[(0, 0)]+[(1, -2)]*2


def limitation():
    # (W,c,d)=(9,4,1), (p,q)=(-1,2). Check the three ordered counts.
    # Black sites go to white indices l, l+1, l-4 for stay, east, north.
    results = []
    for exps in [(1, 1, 1), (2, 1, 0), (3, 0, 0)]:
        b = tuple(1+2*j for j in exps)
        # At j=1, a=-1. Thus a=-j. East total is 9a+4b=4-j.
        east = tuple(4-j for j in exps)
        count = 0
        for s in product(colors, repeat=9):
            if tuple(s.count(i) for i in colors) != b:
                continue
            target = rotation(s, -4)
            # Only horizontal color at 0 is free, then conservation is deterministic.
            for first in colors:
                h = [first]
                for x, y in zip(s, target):
                    if h[-1] == x or y not in (h[-1], x):
                        break
                    h.append(h[-1]+x-y)
                else:
                    if h[-1] == first and tuple(h[:-1].count(i) for i in colors) == east:
                        count += 1
        results.append(count)
    a, b, c = results
    assert results == [132, 54, 18] and a < 3*b and a-3*b+3*c == 24
    print("limitation C111 C210 C300 and e3 coefficient", *results, a-3*b+3*c)


if __name__ == "__main__":
    assert __debug__
    for width in range(3, 8):
        check_width(width)
    endpoint()
    limitation()
