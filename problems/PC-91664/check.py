"""Exact checks for the weighted-walk small-r comparison. Python 3.8+."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import prod


def integrals(m):
    # Ordered pairs of nonconsecutive rods that intersect if on the same row.
    mass = {}
    for a in permutations(range(m + 1)):
        intervals = [sorted(pair) for pair in zip(a, a[1:])]
        key = tuple((i, j) for i, (l, u) in enumerate(intervals)
                    for j, (v, w) in enumerate(intervals)
                    if i + 1 < j and (j-i) % 2 == 0 and l <= w and v <= u)
        counts = [sum(l <= t < u for l, u in intervals) for t in range(m)]
        mass[key] = mass.get(key, 0) + Q(1, prod(counts))
    assert sum(mass.values()) == 2**m
    C = B = Q(0)
    for jumps in product((-1, 1), repeat=m-1):
        y = [0]
        for d in jumps:
            y.append(y[-1] + d)
        weight = sum(w for key, w in mass.items()
                     if all(y[i] != y[j] for i, j in key))
        C += weight
        if min(y) == y[0] and max(y) == y[-1]:
            B += weight
    return B, C


def unfold(y):
    # Absolute levels, normalized input minimum zero. Endpoints stay put.
    y = list(y)
    start = 0
    spans = []
    while start < len(y):
        low = y[start]
        assert low == min(y[start:])
        high = max(y[start:])
        end = max(i for i in range(start, len(y)) if y[i] == high) + 1
        spans.append(high-low)
        y[end:] = [2*high-v for v in y[end:]]
        if end < len(y):
            assert y[end] == high + 1 == min(y[end:])
        start = end
    assert all(x > z >= 0 for x, z in zip(spans, spans[1:]))
    assert sum(spans) + len(spans) - 1 == y[-1]
    return y, spans


def fold(y, spans):
    # Find every upper level of a piece from the span list alone.
    y = list(y)
    high = -1
    boundaries = []
    for span in spans:
        high += span + 1
        end = max(i for i, v in enumerate(y) if v == high) + 1
        boundaries.append((end, high))
    assert boundaries[-1][0] == len(y)
    for end, high in reversed(boundaries[:-1]):
        y[end:] = [2*high-v for v in y[end:]]
    return y


def test_unfolding():
    assert unfold([0, 1, 0]) == ([0, 1, 2], [1, 0])
    count = 0
    for m in range(1, 14):
        for jumps in product((-1, 1), repeat=m-1):
            y = [0]
            for step in jumps:
                y.append(y[-1] + step)
            lo = min(y)
            cut = y.index(lo)
            left = [a-lo-1 for a in reversed(y[:cut])]
            right = [a-lo for a in y[cut:]]
            L, ls = unfold(left) if left else ([], [])
            R, rs = unfold(right)
            level = L[-1]+1 if L else 0
            z = L + [v+level for v in R]
            assert min(z) == z[0] == 0 and max(z) == z[-1]
            assert all(abs(v-w) == 1 for v, w in zip(z, z[1:]))
            old = left + [v-1 for v in right]
            assert all(z[i] != z[j] or old[i] == old[j]
                       for i in range(m) for j in range(i))
            # Decode from z, cut and the two lists.
            A = fold(z[:cut], ls)[::-1] if cut else []
            C = fold([u-z[cut] for u in z[cut:]], rs)
            reconstructed = [a+1 for a in A] + C
            assert [u-reconstructed[0] for u in reconstructed] == y
            count += 1
    print("row words unfolded and reconstructed", count)


def canonical(state):
    # Both coordinate reflections preserve step weights.
    ordered = sorted(state, key=lambda t: t[2])
    return min(tuple((sx*x, sy*y, a) for x, y, a in ordered)
               for sx, sy in product((-1, 1), repeat=2))


def graph(k):
    # Construct the finite-memory automaton described in #16779, Section 3.
    states = [()]
    ids = {(): 0}
    T = []
    for s in states:
        row = [[], []]
        blocked = {(x, y) for x, y, a in s}
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            if (dx, dy) in blocked:
                continue
            w = [(-dx, -dy, k-1)]
            for x, y, a in s:
                if abs(x-dx) + abs(y-dy) <= a-1:
                    w.append((x-dx, y-dy, a-1))
            u = canonical(w)
            if u not in ids:
                ids[u] = len(states)
                states.append(u)
            row[abs(dy)].append(ids[u])
        T.append(row)
    return T


def direct_suffix_graph():
    # Independent comparison: save all of the last nine steps, uncompressed.
    # For a new step, check all suffix sums of lengths one through ten.
    states = [()]
    ids = {(): 0}
    T = []
    for w in states:
        row = [[], []]
        for step in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            next_word = w + (step,)
            x = y = 0
            for dx, dy in reversed(next_word):
                x += dx
                y += dy
                if x == y == 0:
                    break
            else:
                target = next_word[-9:]
                if target not in ids:
                    ids[target] = len(states)
                    states.append(target)
                row[abs(step[1])].append(ids[target])
        T.append(row)
    return T


def weight_counts(T):
    from collections import Counter
    paths = Counter({(0, 0): 1})
    for n in range(1, 20):
        updated = Counter()
        for (state, degree), count in paths.items():
            for weight, targets in enumerate(T[state]):
                for new in targets:
                    updated[new, degree + weight] += count
        paths = updated
        total = Counter()
        for (state, degree), count in paths.items():
            total[degree] += count
        yield total


def powers(T, h, p, q):
    # r = p*x/(q*(1+x)). G = q*(1+x)*T(r).
    # Polynomials are stored in ascending powers, including leading zeros.
    f = [[1] for row in T]
    for step in range(h+1):
        g = []
        for hh, vv in T:
            hor = ([q*sum(e) for e in zip(*(f[i] for i in hh))]
                   if hh else [0]*len(f[0]))
            vert = ([p*sum(e) for e in zip(*(f[i] for i in vv))]
                    if vv else [0]*len(f[0]))
            g.append([a+b+c for a, b, c in zip(hor+[0], [0]+hor, [0]+vert)])
        if step == h:
            return f, g
        f = g


def residuals(f, g, p, q, a, b, c):
    # c*G*f - (a*q*(1+x) + b*p*x)*f compares with (a+b*r)/c.
    return [c*u - a*q*(v+w) - b*p*w
            for row, nextrow in zip(f, g)
            for u, v, w in zip(nextrow, row+[0], [0]+row)]


def memory_comparison():
    T = graph(10)
    assert len(T) == 727
    print("memory-10 states", len(T))
    full = direct_suffix_graph()
    assert len(full) == 25573
    assert list(weight_counts(full)) == list(weight_counts(T))
    print("uncompressed states", len(full), "counts match by degree through length 19")
    for p, q, slope in [(7, 250, 3358), (17, 500, 3274)]:
        f, g = powers(T, 18, p, q)
        assert len(f) == len(g) == len(T)
        assert all(len(v) == 19 for v in f) and all(len(v) == 20 for v in g)
        lo = residuals(f, g, p, q, 1000, slope, 1000)
        assert len(lo) == 20*len(T) and min(lo) >= 0
        print("through", Q(p, q), "lower slope", Q(slope, 1000),
              "negative coefficients", sum(x < 0 for x in lo))
        if p == 7:
            hi = residuals(f, g, p, q, 102951, 230500, 100000)
            assert len(hi) == 20*len(T) and max(hi) <= 0
            print("through", Q(p, q), "upper intercept", Q(102951, 100000),
                  "slope", Q(2305, 1000), "positive coefficients", sum(x > 0 for x in hi))


def span_sign(c, r):
    # Sign of the span-two polynomial at u=1+c*r, divided by r^4
    # and (u^2+u+1)^2, with continuous extension to r=0.
    u = 1+c*r
    return u*c*((u*c)**2-1)*((c-1)*u-1)*(u+1)**2/(u*u+u+1)**2 - 2


def cells():
    s, t = Q(7, 250), Q(17, 500)
    a, b = Q(3247, 1000), Q(2287, 1000)
    assert 2*Q(91163, 48) < a**7
    assert span_sign(b, t) < 0 < span_sign(Q(2288, 1000), t)
    assert span_sign(Q(2305, 1000), s) < 0 < span_sign(Q(2306, 1000), s)
    assert span_sign(Q(2397, 1000), Q(0)) > 0
    assert Q(3274, 1000) > a
    assert Q(3358-2397, 1000) > a-b
    assert Q(3274-2306, 1000) > a-b
    assert Q(2951, 100000) < Q(1, 30) < Q(3274-2288, 1000)*t
    print("old pair width at", s, "between", Q(3358-2306, 1000)*s, "and", Q(2951, 100000))
    print("old pair width at", t, "at least", Q(3274-2288, 1000)*t)
    N = 100000
    assert N*t == 3400
    widths = []
    for j in range(3400):
        lower, upper = 1+b*j/N, 1+a*(j+1)/N
        assert lower <= upper and upper-lower < Q(1, 30)
        widths.append(upper-lower)
    assert upper-lower == max(widths) == Q(3266287, 10**8)
    print("new last cell", lower, upper, "max width", max(widths))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    test_unfolding()
    for m in range(1, 8):
        B, C = integrals(m)
        print("stretches", m, "bridge", B, "all", C)
    assert C == Q(91163, 48)
    memory_comparison()
    cells()
