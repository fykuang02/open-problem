"""Exact local checks for precision.md, strict.md and symbols.md. Python 3.10+.

Run python -I -B -OO check_local.py. Each listed model and each changed bond
uses all 2**n spin states, n <= 8. The checks cover these finite examples only.
They do not test an infinite-volume limit, a critical point or an exponent.
"""
from fractions import Fraction as F
from itertools import combinations
from math import prod


def verify(ok, *where):
    if not ok:
        raise ArithmeticError(where)


def matrix(n, entry):
    return [[entry(i, j) for j in range(n)] for i in range(n)]


def multiply(a, b):
    columns = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) for col in columns] for row in a]


def inverse(a):
    n = len(a)
    identity = matrix(n, lambda i, j: F(i == j))
    m = [r + e for r, e in zip(a, identity)]
    for i in range(n):
        pivot = m[i][i]
        verify(pivot > 0, "covariance pivot", i)
        m[i] = [x / pivot for x in m[i]]
        for j in range(n):
            if j != i:
                m[j] = [x - m[j][i] * y for x, y in zip(m[j], m[i])]
    result = [row[n:] for row in m]
    verify(multiply(a, result) == identity, "inverse")
    return result


def psd(a):
    """Exact symmetric elimination. A zero diagonal requires a zero row."""
    m = [row[:] for row in a]
    n = len(m)
    verify(all(m[i][j] == m[j][i] for i, j in combinations(range(n), 2)), "symmetry")
    for i in range(n):
        pivot = m[i][i]
        if pivot < 0:
            return False
        if pivot == 0:
            if any(m[i][i+1:]):
                return False
            continue
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                m[j][k] -= m[j][i] * m[i][k] / pivot
    return True


def moments(weights):
    """Walsh sums of spin monomials. A set bit represents a negative spin."""
    result = weights[:]
    step = 1
    while step < len(result):
        for start in range(0, len(result), 2 * step):
            for i in range(start, start + step):
                x, y = result[i], result[i + step]
                result[i], result[i + step] = x + y, x - y
        step *= 2
    return result


class Spins:
    def __init__(self, edges, fields):
        # Inputs are exp(2K) and exp(2h). Omit the state-independent factors.
        n = len(fields)
        self.bits = [1 << i for i in range(n)]
        factors = [(1 << i, w) for i, w in enumerate(fields)]
        factors += [((1 << i) | (1 << j), w) for (i, j), w in edges.items()]
        verify(all(w >= 1 for _, w in factors), "ferromagnetic weights")
        weights, totals = [], []
        for state in range(1 << n):
            weights.append(prod(w.denominator if (state & mask).bit_count() % 2
                                else w.numerator for mask, w in factors))
            totals.append(n - 2 * state.bit_count())
        z = sum(weights)

        def table(power):
            sums = moments([w * t**power for w, t in zip(weights, totals)])
            return [F(x, z) for x in sums]

        self.raw = table(0)
        linear = table(1)
        # The zero-field calculation uses T^2, the positive-field one uses T.
        zero = all(w == 1 for w in fields)
        self.source = linear if zero else self.raw
        target = table(2) if zero else linear
        self.r = [x - y * target[0] for x, y in zip(target, self.raw)]
        self.s = [self.source[i] for i in self.bits]
        self.mean = [self.raw[i] for i in self.bits]
        self.c = matrix(n, lambda i, j: self.raw[(1 << i) ^ (1 << j)]
                        - self.mean[i] * self.mean[j])

    def check_distances(self, where):
        n = len(self.s)
        verify(min(self.s) > 0, "source normalization", where)
        d = matrix(n, lambda i, j: self.r[(1 << i) ^ (1 << j)] / (self.s[i] * self.s[j]))
        gram = matrix(n - 1, lambda i, j: (d[i][-1] + d[j][-1] - d[i][j]) / 2)
        verify(psd(gram), "normalized distances", where)


def check_precision(model, edges, fields, name):
    n = len(fields)
    p = inverse(model.c)
    residual = [row[:] for row in p]
    for i, w in enumerate(fields):
        residual[i][i] -= 1 + (w - 1)**2 / (4 * w)
    for (a, b), w in edges.items():
        for i, j in ((a, b), (b, a)):
            residual[i][i] -= (w - 1)**2 / (4 * w)
            residual[i][j] += (w - 1 / w) / 4
    verify(psd(residual), "integrated order", name)

    # All pairs include derivatives at absent edges. A singleton tests a field.
    targets = list(combinations(range(n), 2)) + [(a,) for a in range(n)]
    for sites in targets:
        mask = sum(1 << i for i in sites)
        g = model.raw[mask]

        def response(key):
            return model.raw[key ^ mask] - model.raw[key] * g

        dm = [response(bit) for bit in model.bits]
        dc = matrix(n, lambda i, j: response((1 << i) ^ (1 << j))
                    - dm[i] * model.mean[j] - model.mean[i] * dm[j])
        # Differentiate the connected covariance directly in the original graph.
        dp = multiply(multiply(p, dc), p)
        gap = matrix(n, lambda i, j: -dp[i][j])
        for i in sites:
            for j in sites:
                gap[i][j] -= (2*g if i == j else -1 - g*g) / (1 - g*g)
        verify(psd(gap), "precision derivative", name, sites)
        if n == 2 and len(sites) == 2 and all(w == 1 for w in fields):
            verify(not any(map(any, gap)), "isolated pair equality")
    return len(targets)


def check_two_sided(base, edges, fields, name, a, b, alpha):
    """Check symbols.md (3) for every antisymmetric vector by matrix order."""
    n = len(fields)
    ab = (1 << a) | (1 << b)
    g = base.raw[ab]

    def reflect(i):
        # Prism coordinates are Z/3 x Z/2. The pair and cube use binary groups.
        if n == 6:
            return (a + b - i) % 3 + 3 * ((a//3 + b//3 - i//3) % 2)
        return a ^ b ^ i

    verify(all(edges[tuple(sorted((reflect(i), reflect(j))))] == w
               for (i, j), w in edges.items()), "reflection", name, a, b)
    basis = [(1 << i, 1 << reflect(i)) for i in range(n) if i < reflect(i)]

    def restrict(table):
        def entry(i, j):
            x, y = basis[i]
            z, w = basis[j]
            return table[x ^ z] - table[x ^ w] - table[y ^ z] + table[y ^ w]
        return matrix(len(basis), entry)

    initial = restrict(base.r)
    local = restrict([base.raw[i ^ ab] - g*x for i, x in enumerate(base.raw)])
    endpoint = basis.index((1 << a, 1 << b))
    verify(local[endpoint][endpoint] == -2*(1 - g*g), "endpoint sign", name, a, b)
    results = []
    for lam in (-alpha, alpha):
        t = lam / (1 - lam*g)
        changed = dict(edges)
        changed[a, b] *= (1 + t) / (1 - t)
        new = Spins(changed, fields)
        verify(all(y == x + lam*(base.raw[i ^ ab] - g*x)
                   for i, (x, y) in enumerate(zip(base.raw, new.raw))),
               "affine tilt", name, a, b, lam)
        verify(all(new.s[i] == new.s[reflect(i)] for i in range(n)),
               "orthogonality", name, a, b, lam)
        cov = restrict(new.r)
        verify(psd(matrix(len(basis), lambda i, j: -cov[i][j])),
               "tilted covariance sign", name, a, b, lam)
        results.append(cov)
    minus, plus = results
    for i in range(len(basis)):
        for j in range(len(basis)):
            verify((plus[i][j] + minus[i][j]) / 2
                   == initial[i][j] - alpha**2 * local[i][j] * base.r[ab],
                   "two-sided identity", name, a, b, i, j)


def check_tilts(base, edges, fields, name):
    n = len(fields)
    verify(min(base.s) == max(base.s) > 0, "common source", name)
    sigma = base.s[0]
    ntilt = ntriple = unequal = 0
    for (a, b), w in edges.items():
        ab = (1 << a) | (1 << b)
        g = base.raw[ab]
        s = (w - 1) / (w + 1)
        check_two_sided(base, edges, fields, name, a, b, s / 4)
        u = min(s, F(1, 2))
        if fields[0] > 1:
            chi = sum(base.c[0])
            bound = (1 + s) / (1 - s) - 2 * s * sigma**2 / (1 - s*g)
            verify(0 <= base.r[ab] / (2 * sigma * chi) <= 1 / bound
                   <= 1 / (w * (1 - sigma**2)), "deleted-bond response", name, a, b)
        # Include deletion, both signs of a partial change, and the cap in (5).
        for t in sorted({-s, -u, -u / 2, u / 2}):
            changed = dict(edges)
            changed[a, b] = w * (1 + t) / (1 - t)
            new = Spins(changed, fields)
            where = name, a, b, t
            new.check_distances(where)
            d = 1 + t*g
            verify(all(d*x == base.raw[i] + t*base.raw[i ^ ab]
                       for i, x in enumerate(new.raw)), "tilted raw moments", where)
            verify(new.s[a] == new.s[b] == sigma*(1 + t)/d, "endpoint", where)
            ntilt += 1
            for x, y in ((a, b), (b, a)):
                for z in range(n):
                    if z in (a, b):
                        continue
                    yz, xz = (1 << y) | (1 << z), (1 << x) | (1 << z)
                    q = base.source[ab | (1 << z)] / sigma
                    ell, k = base.raw[yz], base.raw[xz]
                    verify(q >= max(g, ell) and k >= g*ell, "GKS", where, x, z)
                    verify(new.s[z] == sigma*(1 + t*q)/d, "third site", where, x, z)
                    r, v, f = (base.r[m] for m in (ab, yz, xz))
                    predicted = ((1 - t)*(1 + t*q)*r,
                                 d*(v + t*f) - t*(ell + t*k)*r,
                                 d*(f + t*v) - t*(k + t*ell)*r)
                    scale = sigma**2 * (1 + t)*(1 + t*q)
                    actual = tuple(scale * new.r[(1 << i) | (1 << j)]
                                   / (new.s[i] * new.s[j])
                                   for i, j in ((x, y), (y, z), (x, z)))
                    verify(actual == predicted, "strict.md (3)", where, x, z)
                    if -u <= t < 0:
                        vtilt = -t
                        slack = (2*(r + v) - f
                                 - vtilt*((1 - vtilt)*r + 3*v)/(1 + 2*vtilt))
                        verify(slack >= 0, "precision.md (5)", where, x, z)
                        ntriple += 1
                        unequal += (r != v)
    return ntilt, ntriple, unequal


def main():
    # The two tests exercise both failure branches of the semidefinite test.
    verify(not psd([[F(0), F(1)], [F(1), F(1)]]), "zero-pivot control")
    verify(not psd([[F(1), F(2)], [F(2), F(1)]]), "negative-pivot control")
    pair = {(0, 1): F(5, 3)}
    cube = {(i, i ^ (1 << j)): w for i in range(8)
            for j, w in enumerate((F(6, 5), F(7, 4), F(4))) if not i & (1 << j)}
    prism = {(i, j): F(3, 2) for layer in (range(3), range(3, 6))
             for i, j in combinations(layer, 2)}
    prism.update({(i, i + 3): F(3) for i in range(3)})
    mixed = {(0, 1): F(5, 4), (0, 2): F(7, 5), (1, 2): F(2),
             (2, 3): F(9, 4), (0, 3): F(3, 2)}
    for label, field in (("zero", F(1)), ("positive", F(7, 6))):
        precision = tilts = triples = asymmetric = 0
        for graph, n, edges in (("pair", 2, pair), ("prism", 6, prism), ("cube", 8, cube)):
            fields = [field] * n
            name = graph, label
            base = Spins(edges, fields)
            precision += check_precision(base, edges, fields, name)
            base.check_distances(name)
            t, r, a = check_tilts(base, edges, fields, name)
            tilts += t
            triples += r
            asymmetric += a
        verify(0 < asymmetric < triples, "both kinds of triples", label)
        print(f"PASS {label} field: {precision} precision derivatives, "
              f"{len(pair) + len(prism) + len(cube)} two-sided identities, {tilts} tilts, "
              f"{triples} triples ({asymmetric} unequal)")

    # A nontransitive graph with one isolated vertex and mixed nonnegative fields.
    fields = [F(1), F(7, 6), F(5, 4), F(1), F(2)]
    count = check_precision(Spins(mixed, fields), mixed, fields, "inhomogeneous")
    print(f"PASS inhomogeneous graph: {count} precision derivatives")
    print("PASS integrated matrix bounds and two negative controls")


if __name__ == "__main__":
    main()
