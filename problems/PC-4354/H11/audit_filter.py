"""Direct CAR check of the high-order matching identity in WEIGHTED.md.

Each vertex of a small open grid is a box with two fermion modes. Its
Hamiltonian is 8 n0 n1 - 2 (N - 1), with two one-particle ground vectors.
Take their incoherent mixture with probabilities 2/5 and 3/5. The physical
seam W hops in each mode with amplitude -1. The trial seam B has amplitudes
-3 and -2. With z = 1/34 this gives the same two coefficients in z B as
weights (3/2, 1) with z = 1/17.

This diagnostic builds the filtered vectors and acts with the Hamiltonian
directly. Its finite examples supplement the analytic proof for all arrays.
Use Python 3.10 or later with only the standard library.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def grid(rows, cols):
    def near(i, j):
        return abs(i // cols - j // cols) + abs(i % cols - j % cols) == 1

    return [(i, j) for i, j in combinations(range(rows * cols), 2) if near(i, j)]


def unique_matchings(size, edges):
    # Enumerate by covered vertex set, allowing all perfect matchings first.
    @lru_cache(None)
    def perfect(vertices):
        if not vertices:
            return [()]
        i = min(vertices)
        return [((i, j),) + tail for u, j in edges if u == i and j in vertices
                for tail in perfect(vertices - {i, j})]

    result = []
    for k in range(size // 2 + 1):
        for vertices in combinations(range(size), 2 * k):
            options = perfect(frozenset(vertices))
            if len(options) == 1:
                result.append(options[0])
    return result


def moves(word, edge, weighted):
    # Bits 2*i, 2*i+1 are the two modes in box i. Exactly one direction
    # acts if the two occupations differ. Count all occupied modes strictly
    # between the endpoints, including boxes away from this seam.
    u, v = edge
    for s in (0, 1):
        a, b = 2 * u + s, 2 * v + s
        if ((word >> a) ^ (word >> b)) & 1:
            between = (word >> (a + 1)) & ((1 << (b - a - 1)) - 1)
            sign = (-1) ** between.bit_count()
            yield word ^ (1 << a) ^ (1 << b), -sign * ((3 - s) if weighted else 1)


def filtered(word, matchings, degree):
    # Multiply the filter by 34**degree so every amplitude is integral.
    # Add all signed contributions BEFORE taking any quadratic form.
    state = Counter()
    for matching in matchings:
        coefficient = (-1)**len(matching) * 34**(degree - len(matching))
        vector = {word: coefficient}
        for edge in reversed(matching):
            out = Counter()
            for a, amplitude in vector.items():
                for b, factor in moves(a, edge, True):
                    out[b] += amplitude * factor
            vector = out
        state.update(vector)
    return state


def check(rows, cols, expected):
    size = rows * cols
    edges = grid(rows, cols)
    matchings = unique_matchings(size, edges)
    degree = max(map(len, matchings))
    counts = Counter(map(len, matchings))
    require([counts[j] for j in range(degree + 1)] == expected, "matching counts")

    norm = diagonal = hopping = 0
    for choices in product((0, 1), repeat=size):
        weight = 2**choices.count(0) * 3**choices.count(1)
        word = sum(1 << (2*i + s) for i, s in enumerate(choices))
        state = filtered(word, matchings, degree)
        for a, amplitude in state.items():
            # Total particle number is conserved, so the chemical term sums
            # to zero. Each doubly occupied box contributes eight.
            require(a.bit_count() == size, "total particle number")
            doubles = sum(((a >> (2*i)) & 3) == 3 for i in range(size))
            norm += weight * amplitude**2
            diagonal += weight * amplitude**2 * 8 * doubles
            hopping += weight * amplitude * sum(
                factor * state[b] for edge in edges
                for b, factor in moves(a, edge, False))

    denominator = 5**size * 34**(2*degree)
    # A seam with unlike initial modes (probability 12/25) gives two
    # orthogonal transfers into empty/doubly occupied boxes, each at cost 8.
    f = Q(12, 25) * (3**2 + 2**2)
    g = Q(12, 25) * (3 + 2)
    d = 8 * f
    z = Q(1, 34)
    x = z*z*f
    Z = sum(c * x**j for j, c in counts.items())
    Zprime = sum(j * c * x**(j-1) for j, c in counts.items() if j)
    require(Q(norm, denominator) == Z, "filter norm")
    require(Q(diagonal, denominator) == z*z*d*Zprime, "box excitation energy")
    require(Q(hopping, denominator) == -2*z*g*Zprime, "seam cross terms")
    print(f"PASS direct CAR {rows}x{cols}, {2**size} mixture components,"
          f" matchings by degree {expected}, norm and both energies")


if __name__ == "__main__":
    check(2, 4, [1, 10, 23, 8])
    check(3, 3, [1, 12, 36, 28])
    check(2, 5, [1, 13, 48, 49, 8])
