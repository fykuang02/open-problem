"""Exact finite examples for YM-E8. Run with python verify_slab.py.

The checks use two reversible Markov chains, not a Wilson ensemble. All
comparisons are rational. Decimal displays are rounded after verification.
"""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import isqrt, lcm, prod

if not __debug__:
    raise SystemExit("Assertions must be enabled.")


def multiply(A, B):
    columns = tuple(zip(*B))
    return [[sum(a * b for a, b in zip(row, col)) for col in columns] for row in A]


def power(A, n):
    I = [[Q(i == j) for j in range(len(A))] for i in range(len(A))]
    while n:
        if n % 2:
            I = multiply(I, A)
        n //= 2
        if n:
            A = multiply(A, A)
    return I


def trace(A):
    return sum(row[i] for i, row in enumerate(A))


# Three levels. A refresh chooses a fresh level, a fresh level inside
# the same block ({0,1} or {2}), or the current level, respectively.
mass = Q(255, 256) ** 2
p = (3 * mass / 4, mass / 4, 1 - mass)
a, b, keep = Q(1, 4), Q(1, 8), Q(1023, 1024)
levels = range(3)
blocks = ((Q(3, 4), Q(1, 4), 0), (Q(3, 4), Q(1, 4), 0), (0, 0, 1))
K = [[(1 - a) * p[j] + (a - b) * blocks[i][j] + b * (i == j)
      for j in levels] for i in levels]

# A cyclic label is retained with probability keep if both levels
# are below 2. Otherwise it is drawn uniformly, including at level 2.
C = [[keep * K[i][j] if max(i, j) < 2 else Q(0) for j in levels] for i in levels]
r = keep * (1 - (1 - a) * p[2])
neutral = [(Q(1), (1, 1, 1)), (a, (p[2], p[2], -mass)), (b, (1, -3, 0))]
charged = [(r, (1, 1, 0)), (keep * b, (1, -3, 0)), (Q(0), (0, 0, 1))]


def mean(x):
    return sum(p[i] * x[i] for i in levels)


def apply(A, x):
    return [sum(row[j] * x[j] for j in levels) for row in A]


def check_basis(A, modes):
    assert len(modes) == len(A)
    for idx, (value, v) in enumerate(modes):
        assert 0 <= value <= 1 and any(v)
        assert apply(A, v) == [value * z for z in v]
        for _, w in modes[:idx]:
            assert mean([v[i] * w[i] for i in levels]) == 0


def filter_check(h, q, k):
    # The neutral eigenvalues at stride h are a**h and b**h, then zeros.
    spectrum = [a**h, b**h] + [Q(0)] * k
    assert sum(spectrum) <= q < 1
    coeff = [Q(1)]
    for root in spectrum[:k]:
        coeff = [(x - root * y) / (1 - root)
                 for x, y in zip([0] + coeff, coeff + [0])]
    B, R = (1 + q) / (1 - q), (q / k) ** k / (1 - q)
    total = sum(map(abs, coeff))
    assert sum(coeff) == 1 and total <= B
    cost = sum((k - j) * abs(c) for j, c in enumerate(coeff))
    assert cost == total * sum(x / (1+x) for x in spectrum[:k])
    assert cost <= B*q
    for x in spectrum:
        assert abs(sum(c * x**j for j, c in enumerate(coeff))) <= R

    # A normalized charged mode has nonconstant modulus u. Its phase
    # drops out, so the modulus evolves under K, not C.
    u = [Q(256, 255), Q(256, 255), Q(0)]
    m = mean(u)
    v = 1 - m * m
    assert mean([x * x for x in u]) == 1 and 0 < v <= h * (1 - r) / (1 - q)
    filtered = [Q(0)] * 3
    for j, c in enumerate(coeff):
        w = apply(power(K, j * h), u)
        assert all(w[i] >= r ** (j * h) * u[i] for i in levels)
        assert mean([abs(u[i] - w[i]) for i in levels]) <= 2 * j * h * (1 - r) * m
        filtered = [x + c * y for x, y in zip(filtered, w)]
    assert mean([(x - m) ** 2 for x in filtered]) <= R**2 * v
    bk = min(B * k, k + B * q)
    assert mean([abs(x - y) for x, y in zip(u, filtered)]) <= 2 * bk * h * (1 - r)
    return bk, R


def enumerate_cycles(P, M):
    # Direct sum over all labelled, rooted cycles at the small period.
    scale = lcm(*(x.denominator for row in P for x in row))
    weights = [[int(x * scale) for x in row] for row in P]
    counts = [defaultdict(int) for _ in range(3)]
    for path in product(range(len(P)), repeat=M):
        w = prod(weights[path[i - 1]][path[i]] for i in range(M))
        for s in range(3):
            counts[s][path[:s + 1]] += w
    return counts, scale**M


def example(D, M):
    states = list(product(levels, range(D)))
    ids = range(len(states))
    pi = [p[i] / D for i, _ in states]
    P = [[(K[i][j] - C[i][j]) / D + (x == y) * C[i][j]
          for j, y in states] for i, x in states]
    assert sum(pi) == 1 and all(sum(row) == 1 and min(row) > 0 for row in P)
    assert all(pi[x] * P[x][y] == pi[y] * P[y][x] for x in ids for y in ids)
    shift = [states.index((i, (x + 1) % D)) for i, x in states]
    assert all(P[shift[x]][shift[y]] == P[x][y] for x in ids for y in ids)

    # For D=3 the two nontrivial characters are complex conjugates.
    # Their exact real products coincide, and their imaginary parts cancel.
    assert D in (2, 3)
    modes = [(z, v, 1, False) for z, v in neutral]
    modes += [(z, v, D - 1, True) for z, v in charged]

    def kernel(t, x, y):
        i, phase = states[x]
        j, other = states[y]
        cosine = Q(1) if phase == other else -Q(1, D - 1)
        return sum(mult * z**t * v[i] * v[j] * (cosine if odd else 1)
                   / mean([c * c for c in v]) for z, v, mult, odd in modes)

    def centered_moment(J, s, z, v, is_charged):
        norm = mean([c * c for c in v])
        expectation = deviation = Q(0)
        for x, (i, left) in enumerate(states):
            for y, (j, right) in enumerate(states):
                cosine = -Q(1, D - 1) if is_charged and left != right else Q(1)
                product_real = cosine * v[i] * v[j] / norm
                expectation += pi[x] * J[x][y] * product_real
                deviation += pi[x] * J[x][y] * abs(product_real - z**s)
        assert expectation == z**s
        square_error = mean([abs(c * c / norm - 1) for c in v])
        assert deviation <= square_error + 2 * s * (1 - z)
        return deviation

    h, q = 2, Q(5, 64)
    H = trace(power(K, h))
    assert H == 1 + q
    for t in (0, 1, h, M):
        T = power(P, t)
        assert trace(T) == sum(mult * z**t for z, _, mult, _ in modes)
        assert all(T[x][y] == pi[y] * kernel(t, x, y) for x in ids for y in ids)
    assert trace(power(P, h)) <= D * H
    Z = trace(power(P, M))
    assert Z > 1
    if M == 5:
        counts, denom = enumerate_cycles(P, M)

    for s in range(3):
        t = M - s
        assert t > h
        T = power(P, t)
        J = power(P, s)
        end = [[kernel(t, y, x) / Z for y in ids] for x in ids]
        total = ground = variation = Q(0)
        for path in product(ids, repeat=s + 1):
            x, y = path[0], path[-1]
            weight = prod(P[i][j] for i, j in zip(path, path[1:]))
            cyclic = weight * T[y][x] / Z
            stationary = pi[x] * weight
            if M == 5:
                assert cyclic == Q(counts[s][path], denom) / Z
            assert cyclic == stationary * end[x][y]
            total += cyclic
            ground += stationary
            variation += abs(cyclic - stationary)
        assert total == ground == 1
        tv = variation / 2
        assert tv == sum(pi[x] * J[x][y] * abs(end[x][y] - 1)
                         for x in ids for y in ids) / 2
        assert tv > 0
        triangle = sum(mult * z**t * centered_moment(J, s, z, v, is_charged)
                       for z, v, mult, is_charged in modes) / (2 * Z)
        assert tv <= triangle
        bounds = []
        for k in (1, 2, 3):
            bk, R = filter_check(h, q, k)
            first = (s + 2 * bk * h + h / (1 - q)) / (t - h)
            sq = min(Q(1), h / ((1 - q) * (t - h)))
            # Compare against (9) exactly by squaring the positive part.
            assert max(0, triangle / (D * (1 + q)) - first)**2 <= R**2 * sq
            floor = isqrt((10**32 * sq) // 1)
            root_upper = Q(floor + 1, 10**16)
            assert root_upper**2 >= sq
            bounds.append(D * (1 + q) * (first + R * root_upper))
        if M == 128:
            assert max(bounds) < 1
        print(f"{D}  {M:3}  {s}   {float(tv):.9f}   {float(min(bounds)):.9f}")


if __name__ == "__main__":
    check_basis(K, neutral)
    check_basis(C, charged)
    print("D    M  s   slab TV       best bound for k = 1, 2, 3")
    for group_order in (2, 3):
        for period in (5, 128):
            example(group_order, period)
    print("Exact finite checks passed.")
