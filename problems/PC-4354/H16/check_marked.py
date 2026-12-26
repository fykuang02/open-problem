"""Exact finite diagnostic for (3)--(5) in PROOF.md. Python 3.10+.

Sites are labelled 0,...,n-1. Charges are 1 for a doublon, -1 for a
holon, and 0 for a singly occupied site. Every ordered site pair is
tested, regardless of geometry. This is not a test of the upstream
Riccati, box, or dimer estimates or a proof at arbitrary n.
"""
from collections import Counter
from functools import lru_cache
from itertools import permutations, product
from math import prod


def check(condition, *details):
    if not condition:
        raise ArithmeticError(details)


def g(x, y):
    if x is None or y is None:
        return 1
    return 0 if x == y else 2 + (x + 1) * (y + 1)


def defects(b):
    return tuple(i for i, v in enumerate(b) if v == 1), tuple(i for i, v in enumerate(b) if v == -1)


def remove(b, path):
    return tuple(0 if i in path else v for i, v in enumerate(b))


@lru_cache(None)
def injections(b):
    ds, hs = defects(b)
    return [(dict(zip(hs, image)), prod(g(x, y) for x, y in zip(hs, image)))
            for image in permutations(ds, len(hs))]


@lru_cache(None)
def Z(b):
    return sum(weight for _, weight in injections(b))


def from_pairs(b):
    """Explicitly enumerate ordered pairs and follow each marked component."""
    ds, _ = defects(b)
    marked = Counter()
    for (first, w1), (second, w2) in product(injections(b), repeat=2):
        inv = {d: h for h, d in second.items()}
        seen = set()
        marks = 0
        for d in ds:
            if d in first.values():
                continue
            path = [d]
            while path[-1] in inv:
                h = inv[path[-1]]
                path.extend((h, first[h]))
                check(len(path) <= len(b), "cycle", b, first, second)
            check(len(set(path)) == len(path) and seen.isdisjoint(path), "intersection", b, path)
            seen.update(path)
            marked[tuple(path)] += w1 * w2
            marks += 1
        check(marks == sum(b), "multiplicity", b, first, second)
    return marked


@lru_cache(None)
def from_paths(b):
    """Independently enumerate oriented paths and residual matching sums."""
    ds, hs = defects(b)
    out = {}
    for k in range(len(hs) + 1):
        for d in permutations(ds, k + 1):
            for h in permutations(hs, k):
                path = tuple(x for pair in zip(d, h) for x in pair) + (d[-1],)
                weight = prod(g(x, y) for x, y in zip(path, path[1:]))
                c = remove(b, path)
                check(sum(c) == sum(b) - 1 and path not in out, "path", b, path)
                out[path] = (weight, Z(c))
    return out


def twice_W(b, bp):
    p, pp = from_paths(b), from_paths(bp)
    overlap = sum(p[path][0] * p[path][1] * pp[path][1] for path in p.keys() & pp.keys())
    return 2 * (sum(b) * Z(b) * Z(bp) - overlap)


def divide(a, b):
    check(b > 0 and a % b == 0, "inexact division", a, b)
    return a // b


def move_rhs(b, bp, z, j):
    """Twice the RHS of (4), also checking reverse moves and the residual."""
    total = 0
    for path, (weight, residual) in from_paths(b).items():
        if z not in path:
            continue
        m = path.index(z)
        left = path[m - 1] if m else None
        right = path[m + 1] if m + 1 < len(path) else None
        wp = path[:m] + (j,) + path[m+1:]
        wnew, new_residual = from_paths(bp)[wp]
        check(residual == new_residual and remove(b, path) == remove(bp, wp), "move context")
        twice_kappa = divide(weight, g(left, z)) * g(left, j) + divide(weight, g(z, right)) * g(j, right)
        rev = divide(wnew, g(left, j)) * g(left, z) + divide(wnew, g(j, right)) * g(z, right)
        check(twice_kappa == rev, "move reversal", b, path, j)
        total += twice_kappa * residual**2
    return total


def delete_rhs(b, bp, i, j):
    """Twice the RHS of (5), checking which path remains after deletion."""
    total = 0
    for path, (weight, residual) in from_paths(b).items():
        for m, (x, y) in enumerate(zip(path, path[1:])):
            if {x, y} != {i, j}:
                continue
            wp = path[:m] + path[m+2:]
            check(wp in from_paths(bp) and remove(b, path) == remove(bp, wp), "deletion context")
            total += divide(weight, g(i, j)) * residual**2
    return total


def main(n=7):
    counts = Counter()
    for b in product((-1, 0, 1), repeat=n):
        q = sum(b)
        if q <= 0:
            continue
        observed = from_pairs(b)
        expected = {path: weight * residual**2 for path, (weight, residual) in from_paths(b).items()}
        check(observed == expected, "marked path weights", b)
        check(sum(expected.values()) == q * Z(b)**2, "normalization", b)
        counts["configurations"] += 1
        counts["marked pairs"] += q * len(injections(b))**2
        counts["oriented paths"] += len(expected)
        for i, j in permutations(range(n), 2):
            if b[i] and not b[j]:
                bp = list(b)
                bp[i], bp[j] = 0, b[i]
                bp = tuple(bp)
                check(twice_W(b, bp) == move_rhs(b, bp, i, j), "(4)", b, i, j)
                counts["doublon moves" if b[i] > 0 else "holon moves"] += 1
            elif b[i] == 1 and b[j] == -1:
                bp = remove(b, (i, j))
                check(twice_W(b, bp) == delete_rhs(b, bp, i, j), "(5)", b, i, j)
                counts["deletions"] += 1
    print("PASS: all positive charges on", n, "sites")
    for name, count in sorted(counts.items()):
        print(name, count)


if __name__ == "__main__":
    main()
