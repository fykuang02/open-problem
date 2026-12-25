from geometry import *


@lru_cache(None)
def flow_key(a, b, S, pair):
    # Positive on first edge of a wedge; antisymmetric under interchange.
    def name(u, v):
        return min(
            "f"
            + str(p[v])
            + "".join(sorted(str(p[i]) for i in S))
            + "_"
            + "".join(sorted(str(p[i]) for i in pair))
            for p in ISO
            if p[u] == 0
        )

    x, y = name(a, b), name(b, a)
    return min(x, y), (x > y) - (x < y)


def flow(a, S, pair, cross):
    for b in cross:
        k, v = flow_key(a, b, S, pair)
        if v:
            yield k, v


def plaque(cross, m, A, B):
    for b in cross:
        yield "q" + str(m) + str(int(b in A) + int(b in B)), 1


def patterns4():
    for bits in product(range(2), repeat=4):
        if not all(bits):
            yield ["q" + str(bits[i]) + str(bits[i - 1] + bits[(i + 1) % 4]) for i in range(4)]


def detailed():
    for h in ALL:
        left = frozenset(k for k, v in zip((1,) + RING, h) if v & 1)
        right = frozenset(k for k, v in zip((0,) + RING, h) if v & 2)
        cross = left & right
        l, r = left | {0}, right | {1}
        for a, b in product(left, right):
            yield h, path(0, a, left), path(1, b, right), shape(a, b, 1), (
                *plaque(cross, 1, [a], [b]),
                *flow(0, l, frozenset([0, a]), cross),
                *flow(1, r, frozenset([1, b]), cross),
            )
        for A, B in product(combinations(left, 2), combinations(right, 2)):
            yield h, chord(0, left), chord(1, right), None, (
                *plaque(cross, 0, A, B),
                *flow(0, l, frozenset(A), cross),
                *flow(1, r, frozenset(B), cross),
            )
