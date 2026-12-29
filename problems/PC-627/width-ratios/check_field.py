"""Deterministic finite-graph regression for field.md and response.md.

Exact spin sums and connected current masses on a single spin and two
small weighted graphs.
Fields are logs of rationals, enclosed using a convergent series. These tests
do not establish the inequalities for general graphs, critical limits, or
comparisons between infinite-volume thermal widths.
"""

from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import prod


def check(condition, *description):
    if not condition:
        raise ArithmeticError(description)


def subsets(vertices):
    for size in range(len(vertices) + 1):
        yield from map(frozenset, combinations(sorted(vertices), size))


def log_bounds(r):
    """Enclose log(r) for r >= 1 by the atanh series and a geometric tail."""
    check(r >= 1, "log domain", r)
    if r > 2:
        k = r.numerator.bit_length() - r.denominator.bit_length()
        if r < 2**k:
            k -= 1
        a, b = log_bounds(F(2))
        c, d = log_bounds(r / 2**k)
        return k*a + c, k*b + d
    x = (r - 1) / (r + 1)
    length = 30
    lo = 2 * sum(x**k / k for k in range(1, 2 * length, 2))
    hi = lo + 2 * x**(2 * length + 1) / ((2 * length + 1) * (1 - x*x))
    return lo, hi


def solve_ones(matrix):
    """Solve a positive definite rational system with all-ones right side."""
    rows = [row + [F(1)] for row in matrix]
    for i, row in enumerate(rows):
        pivot = row[i]
        check(pivot > 0, "Gram pivot", i)
        rows[i] = [item / pivot for item in row]
        for j in range(len(rows)):
            if i != j:
                mult = rows[j][i]
                rows[j] = [x - mult * y for x, y in zip(rows[j], rows[i])]
    return [row[-1] for row in rows]


def test_graph(n, edges):
    """Edges carry rational exp(K). At the second temperature use exp(2K)."""
    vertices = frozenset(range(n))
    sets = list(subsets(vertices))

    @cache
    def configs(a):
        result = []
        for bits in product((-1, 1), repeat=len(a)):
            spin = dict(zip(sorted(a), bits))
            w = prod((r**(spin[x] * spin[y]) for (x, y), r in edges.items()
                      if x in a and y in a), start=F(1))
            result.append((spin, w, sum(bits)))
        return result

    @cache
    def z(a):
        return sum(w for _, w, _ in configs(a)) / 2**len(a)

    @cache
    def moment(a, k):
        return sum(w * total**k for _, w, total in configs(a)) / (2**len(a) * z(a))

    @cache
    def g(x, y):
        return sum(w * spin[x] * spin[y] for spin, w, _ in configs(vertices)) / (
            2**n * z(vertices))

    s = moment(vertices, 2) / n
    bubble = sum(g(0, x)**2 for x in vertices)
    d4 = (3 * moment(vertices, 2)**2 - moment(vertices, 4)) / n
    for x in vertices:
        check(sum(g(x, y) for y in vertices) == s, "row sum", x)
        check(sum(g(x, y)**2 for y in vertices) == bubble, "bubble", x)
    check(s**4 <= 4 * bubble * d4 <= 48 * s**4, "(1), D4")

    # Normalize the optimizer by G e = 1 on its positive support.
    # All candidate supports are tested, including proper subsets.
    capacity = {}
    single = {}
    double = {}
    for a in sets:
        solution = solve_ones([[g(x, y) for y in sorted(a)] for x in sorted(a)])
        candidates = [capacity[a - {x}] for x in a]
        if all(v >= 0 for v in solution):
            candidates.append(sum(solution, F(0)))
        capacity[a] = max(candidates)
        loss = (moment(vertices, 2) - moment(vertices - a, 2)) / n**2
        check(0 <= loss <= (s/n)**2 * capacity[a], "(2)", a)
        if not a:
            continue
        # Sum over both ordered source labels in the connected component.
        # The complement carries a vacuum. For a double vacuum, fix a root.
        single[a] = z(a) * moment(a, 2) - sum(
            single[c] * z(a - c) for c in subsets(a) if c and c != a)
        double[a] = z(a)**2 - sum(
            double[c] * z(a - c)**2 for c in subsets(a) if min(a) in c and c != a)
        check(single[a] >= 0 and double[a] >= 0, "connected mass", a)

    law = {a: single[a] * z(vertices - a) / (n * s * z(vertices))
           for a in single}
    check(sum(law.values()) == 1, "source normalization")
    component = {a: double[a] * (z(vertices - a) / z(vertices))**2 for a in double}
    for v, x, y in product(vertices, repeat=3):
        triple = sum(w for a, w in component.items() if {v, x, y} <= a)
        check(triple <= 2 * g(v, x) * g(x, y) * g(y, v), "two visits", v, x, y)
    total_loss = F(0)
    expected_hits = [F(0)] * n
    for a in sets:
        exterior = vertices - a
        total_loss += law.get(a, 0) * (n * s - moment(exterior, 2)) / n**2
        hits = [F(1)] * n
        misses = [F(0)] * n
        for c in subsets(exterior):
            if not c:
                continue
            full = z(vertices - c) / z(vertices)
            mixed = z(exterior - c) / z(exterior)
            hit_correction = double[c] * full**2
            miss_term = double[c] * full * mixed
            for v in c:
                hits[v] -= hit_correction
                misses[v] += miss_term
        for v in vertices:
            check(0 <= hits[v] <= 1 - misses[v]**2, "mixed vacua", a, v)
            if len(a) == 1:
                check(hits[v] == g(v, min(a))**2, "switching", a, v)
            expected_hits[v] += law.get(a, 0) * hits[v]
        check(2 * sum(hits) >= bubble * capacity[a], "(3)", a)
    check(3 * s * n**2 * total_loss >= d4, "(4), loss")
    check(max(expected_hits) <= 2 * s/n, "(4), hits")

    # For response.md, use a different deletion law. Fix root 0 in the
    # first colour with one random sink, and take a vacuum in the second.
    def root_moment(a, b, k):
        if b not in a:
            return F(0)
        return sum(w * spin[b] * total**k for spin, w, total in configs(a)) / (
            2**len(a) * z(a))

    pair = {}
    deletion = {}
    loss = {}
    for c in sets:
        if 0 not in c:
            continue
        pair[c] = z(c)**2 * root_moment(c, 0, 1) - sum(
            pair[u] * z(c - u)**2 for u in subsets(c) if 0 in u and u != c)
        check(pair[c] >= 0, "source pair mass", c)
        a = vertices - c
        deletion[a] = pair[c] * (z(a) / z(vertices))**2 / s
        loss[a] = n*s - moment(a, 2)
    check(sum(deletion.values()) == 1, "deletion normalization")
    check(2*s * sum(w * loss[a] for a, w in deletion.items()) == d4, "response (3)")
    roots = [y for x, y in edges if x == 0]
    # Six labelled positions, even if the first two refer to the same site.
    # Extract the connected moment by splitting off the block of the
    # first label. No temperature derivative enters this calculation.
    def sixth(b):
        @cache
        def raw(mask):
            k = (mask >> 2).bit_count()
            return sum(w * (spin[0] if mask & 1 else 1)
                       * (spin[b] if mask & 2 else 1) * total**k
                       for spin, w, total in configs(vertices)) / (2**n*z(vertices))

        @cache
        def cumulant(mask):
            ans = raw(mask)
            least = mask & -mask
            a = (mask-1) & mask
            while a:
                if a & least:
                    ans -= cumulant(a)*raw(mask ^ a)
                a = (a-1) & mask
            return ans

        return cumulant(63)

    check(sixth(0) == 8*s*d4, "coincident normalization")
    derivatives = {}
    for b in roots:
        def bond_covariance(k):
            return sum(w * (spin[0]*spin[b] - g(0, b)) * total**k
                       for spin, w, total in configs(vertices)) / (2**n * z(vertices))

        ds = bond_covariance(2)
        dd4 = 6*n*s*ds - bond_covariance(4)
        derivatives[b] = ds, dd4
        check(0 < dd4 <= 8*s*d4, "response (1)", b)
        check(sixth(b) + dd4 == 8*s*d4, "sixth identity", b)
        check(2 * 41472**2 * (dd4/(8*s*d4))**2 >= (ds/(2*s*s))**5,
              "response (1), lower", b)
        ds_mass, dd4_mass = F(0), F(0)
        for a, w in deletion.items():
            row = root_moment(a, b, 1)
            d4_local = 3 * row * moment(a, 2) - root_moment(a, b, 3)
            ds_mass += w * row
            dd4_mass += w * (d4_local + 6 * row * loss[a])
        check((ds, dd4) == (2*s*ds_mass, 2*s*dd4_mass), "response (7)", b)

    def response(exp_h, beta):
        terms = [(w**beta * exp_h**total, total)
                 for _, w, total in configs(vertices)]
        norm = sum(w for w, _ in terms)
        mean = sum(w * total for w, total in terms) / norm
        variance = sum(w * (total - mean)**2 for w, total in terms) / norm
        return mean/n, variance/n

    degree_lo = sum(log_bounds(r)[0] for edge, r in edges.items() if 0 in edge)
    fields = [F(1001, 1000), F(11, 10), F(3, 2), F(2), F(5), F(10), F(2**200)]
    for exp_h in fields:
        lo, hi = log_bounds(exp_h)
        m, derivative = response(exp_h, 1)
        check(1 - m/(s*hi) <= lo**2 * d4/(6*s), "(5)", exp_h)
        check((hi * derivative)**4 <= 16 * lo * m * bubble, "marked", exp_h)
        check(m**3 <= 1296 * lo * bubble, "(6)", exp_h)
        check(2 * (1 - m/(s*lo)) >= min(1, hi**2 * s**3/(8 * 1296 * bubble)),
              "(1), deficit", exp_h)
        # Finite analogue of (8), using beta=2 in place of criticality.
        # Set M=m_2(h)/h and multiply (8) by h, with t=2-1.
        top, _ = response(exp_h, 2)
        check(top**3 <= 1296 * (lo + degree_lo * top) * bubble, "(8)", exp_h)

        def tilted(a, observ):
            return sum(w * exp_h**total * observ(spin, total)
                       for spin, w, total in configs(a)) / (2**len(a) * z(a))

        # Use the reflection exchanging the two roots for the second identity.
        norms = {a: tilted(a, lambda spin, total: 1) for a in sets}
        scale = {a: w * (norms[a]/norms[vertices])**2 for a, w in deletion.items()}
        check(derivative == s * sum(scale.values()), "response (2), first", exp_h)
        for b in roots:
            partial = tilted(vertices, lambda spin, total:
                             spin[0]*spin[b]*(total-n*m)) / norms[vertices]
            via_law = sum(w * tilted(a, lambda spin, total: spin[b]) / norms[a]
                          for a, w in scale.items() if b in a)
            check(partial == 2*s*via_law, "response (2), second", b, exp_h)
            ds, dd4 = derivatives[b]
            check(hi*ds - lo**3*dd4/6 <= partial <= 2*m*derivative,
                  "response (8)", b, exp_h)
    print(f"PASS n={n}, {len(sets)} deletion sets, {len(fields)} fields")


if __name__ == "__main__":
    # Triangular prism and cube, with different strengths by direction.
    prism = {(x, y): (F(5, 4) if x//3 == y//3 else F(3, 2))
             for x, y in combinations(range(6), 2) if x//3 == y//3 or y == x+3}
    directions = {1: F(11, 10), 2: F(6, 5), 4: F(7, 5)}
    cube = {(x, y): directions[x ^ y] for x, y in combinations(range(8), 2)
            if x ^ y in directions}
    test_graph(1, {})
    test_graph(6, prism)
    test_graph(8, cube)
