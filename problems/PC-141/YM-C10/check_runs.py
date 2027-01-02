"""Exact small-matrix tests for a differentiated four-link word.

Run with Python 3, standard library only. Each differentiated letter is
multiplied by 1000 so that the entire comparison uses Gaussian integers.
Both matrix traces and the real Frobenius basis are unnormalized.
"""

from itertools import combinations, product
from math import gcd, prod

if not __debug__:
    raise SystemExit("Enable assertions")

# Gaussian integers as (real, imaginary). Matrices are row-major 2x2 tuples.
zero, one, imag = (0, 0), (1, 0), (0, 1)
I = (one, zero, zero, one)
units = (one, imag, (-1, 0), (0, -1))
G = (-247, -375, -375, -375)


def add(z, w):
    return (z[0] + w[0], z[1] + w[1])


def scale(n, z):
    return (n * z[0], n * z[1])


def mul(z, w):
    a, b = z
    c, d = w
    return (a*c - b*d, a*d + b*c)


def dagger(A):
    return tuple((x, -y) for x, y in (A[0], A[2], A[1], A[3]))


def mm(A, B):
    a, b, c, d = A
    e, f, g, h = B
    return (add(mul(a, e), mul(b, g)), add(mul(a, f), mul(b, h)),
            add(mul(c, e), mul(d, g)), add(mul(c, f), mul(d, h)))


def trace(A):
    return add(A[0], A[3])


def monomial(swap, a, b):
    x, y = units[a], units[b]
    return (zero, x, y, zero) if swap else (x, zero, zero, y)


basis = tuple(tuple(c if i == j else zero for i in range(4))
              for j in range(4) for c in (one, imag))


def derivative(X, E, g):
    flip = mm(mm(X, dagger(E)), X)
    return tuple(add(scale(1000 + g, a), scale(g, b)) for a, b in zip(E, flip))


def matrices(word):
    return [[X] + [derivative(X, E, g) for E in basis]
            for X, g in zip(word, G)]


def direct(dx, dy, subset):
    # Brute-force real matrix units, without expanding into flip patterns.
    adjoint = same = zero
    choices = [range(1, 9) if i in subset else (0,) for i in range(4)]
    for directions in product(*choices):
        A = B = I
        for i, j in enumerate(directions):
            A = mm(A, dx[i][j])
            B = mm(B, dy[i][j])
        adjoint = add(adjoint, trace(mm(A, dagger(B))))
        same = add(same, trace(mm(A, B)))
    return adjoint, same


def pieces(word, flips):
    # The k holes are the matrix units or their adjoints.
    runs = [I]
    for i, X in enumerate(word):
        if i not in flips:
            runs[-1] = mm(runs[-1], X)
        elif flips[i]:
            runs[-1] = mm(runs[-1], X)
            runs.append(X)
        else:
            runs.append(I)
    return runs


def crossing(X, Y):
    # Two same-order words, with opposite types of hole at matching positions.
    # The column of hole j is the row of hole j+k. Each intervening
    # matrix therefore links the column j to the column j+k+1.
    k = len(X) - 1
    arcs = X[1:k] + [mm(X[k], Y[0])] + Y[1:k] + [mm(Y[k], X[0])]
    visited = set()
    result = one
    count = 0
    for start in range(2*k):
        if start in visited:
            continue
        cursor, A = start, I
        while cursor not in visited:
            visited.add(cursor)
            A = mm(A, arcs[cursor])
            cursor = (cursor + k + 1) % (2*k)
        assert cursor == start
        result = mul(result, trace(A))
        count += 1
    assert count == gcd(k + 1, 2*k) <= k - 1
    return result


def prediction(X, Y, subset):
    k = len(subset)
    adjoint = same = zero
    for pattern in product((False, True), repeat=k):
        flips = dict(zip(subset, pattern))
        x, y = pieces(X, flips), pieces(Y, flips)
        z = one
        for A, B in zip(x, y):
            z = mul(z, trace(mm(A, dagger(B))))
        weight = prod((G[i] if flips[i] else 1000 + G[i])**2 for i in subset)
        adjoint = add(adjoint, scale(weight, z))
        complement = {i: not flips[i] for i in subset}
        other = crossing(x, pieces(Y, complement))
        w = prod(G[i] * (1000 + G[i]) for i in subset)
        same = add(same, scale(w, other))
    return scale(2**k, adjoint), scale(2**k, same)


def check(label, X, Y):
    assert all(mm(A, dagger(A)) == I for A in X + Y)
    dx, dy = matrices(X), matrices(Y)
    counts = [0, 0, 0, 0]
    for k in (2, 3, 4):
        for subset in combinations(range(4), k):
            observed = direct(dx, dy, subset)
            predicted = prediction(X, Y, subset)
            assert observed == predicted, (label, subset, observed, predicted)
            counts[0] += 1
            counts[1] += 8**k
            counts[2] += observed[0] != zero
            counts[3] += observed[1] != zero
            if X == Y:
                value = 2**k * 2**(k+1) * prod(
                    (1000 + G[i])**2 + G[i]**2 for i in subset)
                assert observed[0] == (value, 0)
    assert counts[:2] == [11, 6528]
    print(label, *counts)
    return counts


if __name__ == "__main__":
    X = tuple(monomial(*spec) for spec in
              ((1, 0, 2), (0, 1, 2), (1, 3, 0), (0, 2, 1)))
    Y = tuple(monomial(*spec) for spec in
              ((1, 1, 2), (0, 0, 2), (1, 2, 0), (0, 3, 1)))
    Z = tuple(monomial(*spec) for spec in
              ((0, 1, 3), (1, 2, 0), (0, 3, 2), (1, 1, 0)))
    print("words subsets directions nonzero_adjoint nonzero_same")
    for label, other in (("XX", X), ("XY", Y), ("XZ", Z)):
        check(label, X, other)
    print("Exact adjoint run and same-order cycle checks passed.")
