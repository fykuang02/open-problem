"""Exact finite tests only. Python 3.14, standard library."""
from collections import Counter
from itertools import product
from fractions import Fraction


def edges(vertices):
    for u in sorted(vertices):
        for v in sorted(vertices):
            if u < v and sum(abs(a-b) for a, b in zip(u, v)) == 1:
                yield (u, v)


def tilings(v):
    if not v:
        yield ()
        return
    for a, b in edges(v):
        if a != min(v):
            break
        for other in tilings(v - {a, b}):
            yield ((a, b),) + other


def twist(t, axis):
    # Only perpendicular dominoes transverse to axis can contribute.
    # Their transverse projections must share one cell.
    data = []
    for a, b in t:
        if a[axis] != b[axis]:
            continue
        i, j = (axis+1) % 3, (axis+2) % 3
        s = (-1)**sum(a)
        data.append((a[axis], {(a[i], a[j]), (b[i], b[j])},
                     s*(b[i]-a[i]), s*(b[j]-a[j])))
    z = sum(u*y-v*x for h, p, x, y in data for k, q, u, v in data
            if h < k and p & q)
    assert z % 4 == 0
    return z//4


def gadget():
    box = set(product(range(3), range(3), range(2)))
    ring = set(product(range(2), repeat=3)) - {(0, 1, 0), (1, 0, 1)}
    pair = list(tilings(ring))
    outside = list(tilings(box - ring))
    assert len(pair) == 2 and outside
    hist = Counter()
    for t in tilings(box):
        w = [twist(t, i) for i in range(3)]
        assert len(set(w)) == 1
        hist[w[0]] += 1
    diffs = {twist(t + pair[1], i)-twist(t + pair[0], i)
             for t in outside for i in range(3)}
    assert len(diffs) == 1 and abs(next(iter(diffs))) == 1
    print("3x3x2 tilings", sum(hist.values()), "twist counts", sorted(hist.items()))
    print("fixed trit ring, number of exteriors", len(outside), "signed changes", sorted(diffs))
    print("variance", Fraction(sum(w*w*n for w, n in hist.items()), sum(hist.values())))
    # Separate gadgets in a 3x3x4 box, retained in a specified exterior.
    outs = outside[0]
    def lift(t):
        return tuple(tuple((x, y, z+2) for x, y, z in e) for e in t)
    two = Counter(twist(outs+a+lift(outs+b), 0) for a in pair for b in pair)
    assert sorted(two.values()) == [1, 1, 2] and max(two)-min(two) == 2
    print("two independent trit choices", sorted(two.items()))


def plugs(l, m):
    # One-step feasibility is tested by all partial planar matchings.
    v = tuple(product(range(l), range(m)))
    graph = {p: set() for p in range(1 << len(v))}
    es = [(1 << v.index(a)) | (1 << v.index(b)) for a, b in edges(v)]
    covered = {0}
    for e in es:
        covered |= {k | e for k in covered if k & e == 0}
    for p, row in graph.items():
        for c in covered:
            if not p & c:
                row.add((len(graph)-1) ^ (p | c))
    def balance(p):
        return sum((-1)**sum(a) for i, a in enumerate(v) if (p >> i) & 1)
    balanced = {p for p in graph if not balance(p)}
    two = {p: set().union(*(graph[q] for q in graph[p])) for p in balanced}
    assert all(p in row and row <= balanced for p, row in two.items())
    index = {p: i for i, p in enumerate(sorted(balanced))}
    masks = [sum(1 << index[q] for q in two[p]) for p in sorted(balanced)]
    dmax = 0
    allbits = (1 << len(index)) - 1
    for p in balanced:
        reached = 1 << index[p]
        fringe = reached
        d = 0
        while reached != allbits:
            assert fringe
            new = 0
            while fringe:
                bit = fringe & -fringe
                new |= masks[bit.bit_length()-1]
                fringe -= bit
            fringe = new & ~reached
            reached |= fringe
            d += 1
        dmax = max(dmax, d)
    assert dmax <= 2*(2*m+l)
    print(f"{l}x{m} balanced plugs {len(two)} two-step diameter {dmax}")



def moments(l, m):
    """Independent weighted transfer. Edge rewards use units of 1/4."""
    v = tuple(product(range(l), range(m)))

    def floor(p):
        incoming = {(x, y) for x, y in v if (x, y) in p}

        def grow(unused, out, transverse):
            if not unused:
                # x extrusion: vertical site versus overlapping y-domino
                score = sum((1 if u < x else -1)*s*(-1)**(u+w+x+y)
                            for x, y in transverse
                            for side, s in ((incoming, -1), (out, 1))
                            for u, w in side if w in (y, y+1))
                yield frozenset(out), score
                return
            a = min(unused)
            x, y = a
            yield from grow(unused - {a}, out | {a}, transverse)
            for b in ((x+1, y), (x, y+1)):
                if b in unused:
                    ys = transverse + [a] if b[0] == x else transverse
                    yield from grow(unused - {a, b}, out, ys)
        return list(grow(set(v)-incoming, set(), []))

    states = [frozenset(a for i, a in enumerate(v) if (p >> i) & 1)
              for p in range(1 << len(v))]
    one = {p: floor(p) for p in states}
    bal = [p for p in states if sum((-1)**sum(a) for a in p) == 0]
    idx = {p: i for i, p in enumerate(bal)}
    n = len(bal)
    rows = [{} for p in bal]
    for i, p in enumerate(bal):
        for q, s in one[p]:
            for r, t in one[q]:
                j = idx[r]
                a, b, c = rows[i].get(j, (0, 0, 0))
                rows[i][j] = (a+1, b+s+t, c+(s+t)**2)
    for i, row in enumerate(rows):
        for j, (a, b, c) in row.items():
            assert rows[j][i] == (a, -b, c)
    if (l, m) == (3, 3):
        assert rows[0][0] == (229, 0, 32)
    tiny = 1e-13
    h = [1.]*n
    for _ in range(1000):
        z = [sum(a*h[j] for j, (a, _, _) in row.items()) for row in rows]
        lam = z[0]
        err = max(abs(t/lam-x) for t, x in zip(z, h))
        h = [t/lam for t in z]
        if err < tiny:
            break
    assert err < tiny
    norm = sum(x*x for x in h)
    pi = [x*x/norm for x in h]
    g = [sum(b*h[j] for j, (_, b, _) in row.items())/(lam*h[i])
         for i, row in enumerate(rows)]
    u = [0.]*n
    for _ in range(1000):
        z = [g[i]+sum(a*h[j]*u[j] for j, (a, _, _) in row.items())/(lam*h[i])
             for i, row in enumerate(rows)]
        mean = sum(w*t for w, t in zip(pi, z))
        err = max(abs(t-mean-x) for t, x in zip(z, u))
        u = [t-mean for t in z]
        if err < tiny:
            break
    assert err < tiny
    den = 16*2*l*m
    opt = sum(h[i]*h[j]*(c+2*b*(u[j]-u[i])+a*(u[j]-u[i])**2)
              for i, row in enumerate(rows) for j, (a,b,c) in row.items())/(lam*norm*den)
    # Propagate counts and raw first/second moments, rescaling each step.
    vec = [(1., 0., 0.)] + [(0., 0., 0.)]*(n-1)
    for k in range(1, 129):
        out = []
        for row in rows:
            x = y = z = 0.
            for j, (a,b,c) in row.items():
                f, r, t = vec[j]
                x += a*f
                y += a*r+b*f
                z += a*t+2*b*r+c*f
            out.append((x/lam, y/lam, z/lam))
        vec = out
        x, y, z = vec[0]
        assert abs(y/x) < 1e-9
        if k == 64:
            prev = z/x
    diff = (z/x-prev)/(64*den)
    assert opt > 0 and abs(diff-opt) < 1e-9
    print(f"{l}x{m} v={opt:.10f} variance slope (128 to 256 floors)={diff:.10f}")

if __name__ == "__main__":
    gadget()
    for dims in [(2, 3), (3, 3), (3, 4)]:
        plugs(*dims)

    for dims in [(2, 3), (3, 3)]:
        moments(*dims)
