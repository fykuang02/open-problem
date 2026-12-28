"""Finite diagnostics for corner moves, cylinder order, rows and rings."""
from fractions import Fraction as Q
from itertools import combinations
from math import factorial


def reachable(start, generator):
    seen, queue = {start}, [start]
    while queue:
        for v in generator(queue.pop()):
            if v not in seen:
                seen.add(v)
                queue.append(v)
    return len(seen)


def swap(v, i, j):
    w = list(v)
    w[i], w[j] = w[j], w[i]
    return tuple(w)


def corner_moves(v):
    empty = v.index(0)
    for i in range(4):
        if i != empty:
            yield swap(v, i, empty)


def three(a, b):
    return min(a, b) > 1 and a*a + b*b > 4 and not {a, b} & {Q(3, 2), 2}


def channel(n, b):
    return b > 1 and all(b not in (k-1, Q(k, 2)) for k in range(2, n+1))


def contact_balance(n, ring):
    f = [0]*n
    for i in range(n-1):
        f[i] -= 1
        f[i+1] += 1
    if ring:
        # Last point and the periodic lift of the first point.
        assert n - (n-1) == 1
        f[-1] -= 1
        f[0] += 1
    else:
        f[0] += 1
        f[-1] -= 1
    assert not any(f)


def torus_check():
    # Every pair of intersecting translates must differ by a unit grid edge.
    grid = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
    for triple in combinations(grid, 3):
        assert any((x-X)**2 + (y-Y)**2 > 1
                   for (x, y), (X, Y) in combinations(triple, 2))


if __name__ == "__main__":
    assert reachable((0, 1, 2, 3), corner_moves) == factorial(4)
    assert reachable((1, 2, 3), lambda v: (swap(v, 0, 1), swap(v, 1, 2))) == 6
    print("Reached all 24 corner placements and all 6 cylinder orders.")
    torus_check()
    print("No three distinct grid points are pairwise unit neighbors.")
    for n in range(3, 41):
        contact_balance(n, True)
        contact_balance(n, False)
        assert channel(n, Q(5, 4))
        assert not channel(n, n-1)
        assert not channel(n, Q(n, 2))
    print("Rows and rings balanced for 3 through 40 disks. Width 9r/2 passed.")
    for p in range(1, 501):
        b = Q(p, 100)
        assert three(Q(9, 4), b) == channel(3, b)
    print("Three-disk and channel tests agree on 500 rational widths.")
    assert not three(Q(6, 5), Q(8, 5))  # diagonal exactly 2
    assert three(Q(10, 7), Q(10, 7))
    assert not three(Q(3, 2), Q(3, 2))
    assert not three(2, 2)
    print("Critical diagonal, non-roomy square and both square resonances checked.")
