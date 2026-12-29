"""Exact check of Curvature (4) and (5), using induced spin sums."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import prod


V = frozenset(range(5))
# Values of exp(K_f). The two missing edges give disconnected induced graphs.
edges = {(x, y): F(11 + 2 * x + y, 10)
         for x, y in combinations(sorted(V), 2) if x + y != 4}


def subsets(U):
    for k in range(len(U) + 1):
        yield from map(frozenset, combinations(sorted(U), k))


@cache
def data(U):
    rows = []
    for bits in product((-1, 1), repeat=len(U)):
        spin = dict.fromkeys(V, 0)
        spin.update(dict(zip(sorted(U), bits)))
        w = prod(t ** (spin[x] * spin[y]) for (x, y), t in edges.items())
        rows.append((w, spin))
    return rows


@cache
def Z(U):
    return sum(w for w, _ in data(U)) / 2 ** len(U)


def avg(U, h):
    return sum(w * h(spin) for w, spin in data(U)) / (2 ** len(U) * Z(U))


@cache
def G(U, x, y):
    return avg(U, lambda s: s[x] * s[y])


@cache
def mass(U, x):
    return sum(G(U, x, y) for y in U)


@cache
def connected(A, o):
    """One random sink, both currents together connected on all of A."""
    # Split off the actual component B of o. Its exterior has no sources.
    return Z(A) ** 2 * mass(A, o) - sum(
        connected(B, o) * Z(A - B) ** 2
        for B in subsets(A) if o in B and B != A
    )


def D(U, o, x, y):
    return (G(U, o, x) * mass(U, y) + G(U, o, y) * mass(U, x)) / mass(U, o)


def check_pair(a, b):
    atoms = []
    for A in subsets(V - {b}):
        if a not in A:
            continue
        for B in subsets(V - A):
            if b not in B:
                continue
            w = connected(A, a) * connected(B, b) * Z(V - A - B) ** 2
            if w < 0:
                raise ArithmeticError((a, b, A, B, w))
            atoms.append((w, A, B))
    den = sum(w for w, _, _ in atoms)

    def expect(h):
        return sum(w * h(A, B) for w, A, B in atoms) / den

    def energy(s):
        return s[a] * s[b] - G(V, a, b)

    m2 = avg(V, lambda s: sum(s.values()) ** 2)

    def magnet(s):
        return sum(s.values()) ** 2 - m2

    R = avg(V, lambda s: energy(s) * magnet(s))
    if R * Z(V) ** 2 != 2 * den or den <= 0:
        raise ArithmeticError(("normalization", a, b))
    for (x, y), t in edges.items():
        # Differentiate the covariance by a third cumulant in the full spin law.
        diff = avg(V, lambda s: energy(s) * magnet(s) * (s[x] * s[y] - G(V, x, y))) / R
        copies = expect(lambda A, B: D(V - B, a, x, y) + D(V - A, b, x, y))
        loss = 2 * expect(lambda A, B: G(V, x, y) - G(V - A - B, x, y))
        if diff != copies - loss:
            raise ArithmeticError(("identity", a, b, x, y, diff, copies, loss))
        if diff > (1 - G(V, x, y) * (t ** 4 - 1) / (t ** 4 + 1)) * copies:
            raise ArithmeticError(("inequality", a, b, x, y))
    return len(edges)


if __name__ == "__main__":
    count = sum(check_pair(a, b) for a, b in combinations(sorted(V), 2))
    print(f"Curvature (4)-(5): {count} exact identities and inequalities on five vertices")
