from itertools import permutations, product
from cmath import exp
from math import cos

L = 6
A = (0, 2, 4)
pairs = [tuple(zip(A, b)) for b in permutations((1, 3, 5))]


def dx(a, b):
    return (a - b + L // 2) % L - L // 2


def direct(D, F, C, t):
    def v(P, s):
        if any(s[a] == s[b] for a, b in P):
            return 0
        return 2 ** (-len(P) / 2) * exp(
            0.5j * t / L * sum(dx(a, b) * s[a] for a, b in P)
        )

    words = list(product((-1, 1), repeat=L))
    if C:
        return sum(v(D, s) * v(C, s).conjugate() for s in words) * sum(
            v(C, s) * v(F, s).conjugate() for s in words
        )
    return sum(v(D, s) * v(F, s).conjugate() for s in words)


def loops(D, F, C, t):
    edges = {}
    for u, P in enumerate([D, F, C, C] if C else [D, F]):
        for a, b in P:
            if u in (1, 3):
                a, b = b, a
            layer = 6 * (u in (1, 2) and bool(C))
            edges[a + layer] = (b + layer, dx(a, b) if a % 2 == 0 else -dx(b, a))
    z = 2 ** (-len(edges) // 2)
    while edges:
        i = next(iter(edges))
        w = 0
        while i in edges:
            i, d = edges.pop(i)
            w += d
        assert w % L == 0
        z *= 2 * cos(t * w / (2 * L))
    return z


count = 0
for D, F, C, t in product(pairs, pairs, [(), pairs[0], pairs[-1]], (0.0, 0.34, 3.7)):
    assert abs(direct(D, F, C, t) - loops(D, F, C, t)) < 1e-12
    count += 1
print("overlap and insertion comparisons", count)
