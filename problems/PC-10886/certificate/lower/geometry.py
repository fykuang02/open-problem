"""Enumerate structural constraints on directed and undirected path charges."""

from itertools import permutations, product, combinations
from functools import lru_cache
from sectors import ALL, need
from fractions import Fraction as F

D = range(6)  # +-x,+-y,+-z
RING = (2, 4, 3, 5)
SHAPES = "SAUTZ"


def shape(a, b, ax):
    if a == ax:
        return "S" if b == (ax ^ 1) else "A"
    if b == (ax ^ 1):
        return "A"
    if a == b:
        return "U"
    return "Z" if a == (b ^ 1) else "T"


# sign permutations
ISO = tuple(
    tuple(2 * order[i // 2] + ((i % 2) ^ sign[i // 2]) for i in D)
    for order in permutations(range(3))
    for sign in product(range(2), repeat=3)
)


def subsets(s):
    return (frozenset(c) for k in range(len(s) + 1) for c in combinations(s, k))


@lru_cache(None)
def label(family, a, b, rest):
    # distinguished first direction becomes 0
    return family + min(
        ("" if b is None else str(p[b])) + "".join(sorted(str(p[x]) for x in rest))
        for p in ISO
        if p[a] == 0
    )


def path(a, b, occ):
    return label("p", a, b, occ - {a, b})


def chord(a, occ):
    return label("c", a, None, occ - {a})


def move(a, b, past):
    return label("g", a, b, past)


def vertex_rows():
    for a, b in permutations(D, 2):
        for past in subsets(set(D) - {a, b}):
            for future in subsets(set(D) - {a, b} - past):
                occ = past | future | {a, b}
                yield (
                    path(a, b, occ),
                    path(b, a, occ),
                    *(chord(i, occ) for i in sorted(past | future)),
                ), move(a, b, past), move(b, a, future)
