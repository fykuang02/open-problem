"""Independent finite-ring tests at delta=1/2. Run with python -I test_ring.py.

Build the constrained Hamiltonian in the computational basis, then compare
commutators and all pairwise traces to a separate calculation on local words.
All comparisons are integer equalities. The ring test uses the exact closing
gap, not an approximation by the infinite-volume probability.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import prod

import numpy as np
from scipy.sparse import csr_matrix, vstack


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def shift(s, d):
    return frozenset(x + d for x in s)


def legal(s, radius):
    return all(abs(i-j) > radius for i, j in combinations(s, 2))


def trial_words(radius, width, sign):
    """Reflection odd. Transpose parity sign. Include a chiral diagonal test."""
    choices = [frozenset(i for i in range(width) if m >> i & 1)
               for m in range(1 << width)]
    choices = [a for a in choices if legal(a, radius)]
    # Reflection of the shortest asymmetric legal triple changes the middle pin.
    triple = frozenset((0, radius+1, 2*radius+3))
    pairs = list(product(choices, repeat=2)) + [(triple, triple)]
    seen = set()
    for a, b in pairs:
        if 0 not in a | b or (a, b) in seen:
            continue
        end = max(a | b)
        ar, br = [frozenset(end-i for i in s) for s in (a, b)]
        projected = Counter()
        for key, value in [((a, b), 1), ((ar, br), -1),
                           ((b, a), sign), ((br, ar), -sign)]:
            projected[key] += value
        seen.update(projected)
        if projected[a, b]:
            yield {key: w // projected[a, b] for key, w in projected.items() if w}


def twice_commutator(op, radius):
    """Apply the word rules for [2H,op]. Each word maps b to a."""
    result = Counter()

    def emit(a, b, w):
        offset = -min(a | b)
        result[shift(a, offset), shift(b, offset)] += w

    for (a, b), w in op.items():
        emit(a, b, (len(a)-len(b))*w)
        # Treat the left action and the transpose of the right action.
        for x, y, c in [(a, b, 2*w), (b, a, -2*w)]:
            def term(u, v, coeff):
                if c == 2*w:
                    emit(u, v, coeff)
                else:
                    emit(v, u, coeff)

            for i in range(-radius, max(x | y) + radius + 1):
                hood = frozenset(range(i-radius, i+radius+1))
                if i in x:
                    # The removed pin had excluded all nearby spectators.
                    # At most two allowed spectator pins fit in the hood.
                    rem = x - {i}
                    for k in (0, 1, 2):
                        for extra in combinations(hood - (rem | y), k):
                            u, v = rem.union(extra), y.union(extra)
                            if legal(u, radius) and legal(v, radius):
                                term(u, v, c*(-1)**k)
                elif not hood & x and hood & y:
                    term(x | {i}, y, c)
    return {k: w for k, w in result.items() if w}


def verify(radius, length, width):
    limit = (1 << length) - 1

    def rotate(bits, distance):
        return ((bits << distance) & limit) | (bits >> (length-distance))

    states = [m for m in range(limit+1)
              if all(not m & rotate(m, d) for d in range(1, radius+1))]
    index = {m: j for j, m in enumerate(states)}
    dim = len(states)

    def matrix(triples):
        row, col, data = zip(*triples)
        return csr_matrix((data, (row, col)), shape=(dim, dim), dtype=np.int64)

    # Direct construction uses legal bit strings and a literal one-bit flip.
    def onsite(site):
        bit = 1 << site
        for col, m in enumerate(states):
            if m & bit:
                yield col, col, 1
            if m ^ bit in index:
                yield index[m ^ bit], col, 2

    h = [matrix(onsite(i)) for i in range(length)]  # twice local energy
    H = sum(h)
    current4 = sum(d*(left @ right - right @ left)
                   for d in range(1, radius+1) for i, left in enumerate(h)
                   for right in [h[(i+d) % length]])

    @lru_cache(None)
    def word_matrix(a, b):
        # All translations of the map |b + spectators> -> |a + spectators>.
        x, y = [sum(1 << j for j in s) for s in (a, b)]
        def entries():
            for d in range(length):
                u, v = rotate(x, d), rotate(y, d)
                for col, m in enumerate(states):
                    if m & (u | v) == v:
                        new = m ^ v ^ u
                        if new in index:
                            yield index[new], col, 1
        return matrix(entries())

    def expand(op):
        return sum(w * word_matrix(*pair) for pair, w in op.items())

    current = {}
    for d in range(1, radius+1):
        a, b = frozenset([0]), frozenset([d])
        current[a, b], current[b, a] = d, -d
    J = expand(current)  # omit the common imaginary unit
    require((current4 - 4*J).nnz == 0, "current")

    # Exact spectator counts. F(k) counts open legal strings on k sites.
    @lru_cache(None)
    def F(k):
        return 1 if k <= 0 else F(k-1) + F(k-radius-1)

    @lru_cache(None)
    def cyclic_count(pins):
        xs = sorted(pins)
        # The last interval closes the ring. This factor replaces the
        # infinite-volume PF weight after division by dim.
        return prod(F(j-i-1-2*radius)
                    for i, j in zip(xs, xs[1:] + [xs[0]+length]))

    @lru_cache(None)
    def aligned(a, b):
        if a == b:
            return (), a, a
        offset = -min(a ^ b)
        return ((shift(a-b, offset), shift(b-a, offset)),
                shift(a & b, offset), shift(a | b, offset))

    @lru_cache(None)
    def overlap(ab, cd):
        kind, common, pins = aligned(*ab)
        other, shared, sites = aligned(*cd)
        if kind != other:
            return 0
        if kind:
            return cyclic_count(pins | sites) if legal(common | shared, radius) else 0
        # In the diagonal sector disjoint *intervals* cancel after reflection
        # projection. Their counts depend only on the internal gap products
        # and the two endpoint gaps. Test this omission against the full trace.
        total = 0
        for d in range(-max(sites), max(pins)+1):
            union = pins | shift(sites, d)
            if legal(union, radius):
                total += cyclic_count(union)
        return total

    def predicted(op, other):
        return length * sum(w*v*overlap(ab, cd) for ab, w in op.items()
                            for cd, v in other.items())

    norm = 2*length*sum(d*d*F(length-d-1-2*radius) for d in range(1, radius+1))
    require(int(J.multiply(J).sum()) == norm, "closed-gap current norm")

    for sign in (-1, 1):
        basis = list(trial_words(radius, width, sign))
        images = [twice_commutator(op, radius) for op in basis]
        words = basis + images + [current]
        diam = max(max(a | b) for op in words for a, b in op)
        # One unambiguous alignment, no conflicts across the closing gap.
        require(length > 2*diam + radius, "ring too small")
        bound = length * max(sum(map(abs, op.values())) for op in words)
        require((dim*bound)**2 < 2**63, "possible Gram overflow")
        matrices = [expand(op) for op in basis]
        derivatives = [H @ X - X @ H for X in matrices]
        for X, Y, rule in zip(matrices, derivatives, images):
            require((X.T - sign*X).nnz == 0, "transpose")
            require((Y - expand(rule)).nnz == 0, "commutator")
        rows = vstack([X.reshape((1, dim*dim)) for X in matrices + derivatives + [J]])
        actual = (rows @ rows.T).toarray()
        expected = [[predicted(x, y) for y in words] for x in words]
        require(np.array_equal(actual, expected), "Gram")
        print(f"R={radius}, L={length}, dim={dim}, parity={sign:+d}, "
              f"commutators={len(basis)}, Gram={len(words)}x{len(words)}, "
              f"current norm per site={norm}/{length*dim}: PASS")


if __name__ == "__main__":
    verify(radius=1, length=12, width=5)
    verify(radius=2, length=17, width=5)
