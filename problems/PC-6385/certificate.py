"""Certify normalized energy-current bounds via local trials. Python 3 with SciPy."""

import numpy as np
import scipy
import scipy.sparse as sp
import itertools as it, sys
from collections import defaultdict
from fractions import Fraction as F
from math import prod

if not __debug__:
    raise RuntimeError("Enable assertions")
S = 10**35


def root(R):
    lo, hi = 0, S
    while hi - lo > 1:
        m = (lo + hi) // 2
        if m ** (R + 1) + m * S**R < S ** (R + 1):
            lo = m
        else:
            hi = m
    return lo, hi


# Construct one basis at a time. R, span and sym set the enumeration parameters.
def legal(a):
    s = sorted(a)
    return all(x + R < y for x, y in zip(s, s[1:]))


def norm(a, b):
    d = min(a | b)
    return frozenset(x - d for x in a), frozenset(x - d for x in b)


def add(A, k):
    return all(abs(x - k) > R for x in A)


def neigh(k):
    return set(range(k - R, k + R + 1))


def subs(s):
    for l in range(len(s) + 1):
        for a in it.combinations(sorted(s), l):
            if legal(a):
                yield frozenset(a)


def left(a, b):
    for k in sorted(a):
        # removing particle k on output, enforce empty spectators near k
        u = a - {k}
        for v in subs({i for i in neigh(k) if add(u | b, i)}):
            yield norm(u | v, b | v), (-1) ** len(v)
    for k in sorted(set.union(set(), *(neigh(i) for i in b))):
        if add(a, k):
            yield norm(a | {k}, b), 1


def comm(e, flip, number):
    y = defaultdict(int)
    for (a, b), w in e.items():
        y[a, b] += w * (len(a) - len(b)) * number
        for f, c in left(a, b):
            y[f] += flip * w * c
        for (v, u), c in left(b, a):
            y[u, v] -= flip * w * c
    return {k: v for k, v in y.items() if v}


def mirror(a, m):
    return frozenset(m - x for x in a)


def basis():
    seen = set()
    words = list(subs(range(span)))
    for a in words:
        for b in words:
            if 0 not in a | b or (a, b) in seen:
                continue
            m = max(a | b)
            ar = mirror(a, m)
            br = mirror(b, m)
            z = defaultdict(int)
            z[a, b] += 1
            z[b, a] += sym
            z[ar, br] -= 1
            z[br, ar] -= sym
            seen.update(z)
            if z[a, b]:
                yield {f: v // z[a, b] for f, v in z.items()}


def weight(pins):
    ways = prod(counts[max(0, v - u - 1 - 2 * R)] for u, v in zip(pins, pins[1:]))
    return pins[-1] - pins[0], ways


counts = [1]


def entries(e):
    """Unordered Gram entries (in units of rho), split by power of q."""
    groups = defaultdict(list)
    for idx, (a, b) in enumerate(e):
        l = min(a ^ b) if a != b else 0
        fn = lambda u: tuple(sorted(i - l for i in u))
        groups[fn(a - b), fn(b - a)].append((idx, fn(a | b), fn(a & b)))

    for (a, b), rows in groups.items():
        for ii, (u, p, w) in enumerate(rows):
            for z, r, h in rows[: ii + 1]:
                if a or b:
                    if not legal(set(w + h)):
                        continue

                    yield u, z, *weight(tuple(sorted(set(p + r))))
                else:
                    # Disjoint hulls cancel after reflecting a diagonal density.
                    for s in range(-r[-1], p[-1] + 1):
                        t = tuple(sorted(set(p + tuple(c + s for c in r))))
                        if legal(t):
                            yield u, z, *weight(t)


class Form:
    def __init__(self, ops):
        pairs = {}
        self.cols = []
        rows, cols, data = [], [], []
        for j, op in enumerate(ops):
            self.cols.append([])
            for pair, w in op.items():
                i = pairs.setdefault(pair, len(pairs))
                self.cols[-1].append((i, w))
                rows.append(i)
                cols.append(j)
                data.append(w)
        self.size = len(pairs)
        self.terms = list(entries(pairs))
        lo, hi = root(R)
        self.powers = [(S, S)]
        for _ in range(max(d for i, j, d, w in self.terms)):
            l, h = self.powers[-1]
            self.powers.append((l * lo // S, -((-h * hi) // S)))
        change = sp.csc_matrix(
            (data, (rows, cols)), shape=(self.size, len(ops)), dtype=float
        )
        ii, jj, val = [], [], []
        for i, j, d, w in self.terms:
            ii.append(i)
            jj.append(j)
            val.append(w * self.powers[d][0] / S * (0.5 if i == j else 1.0))
        g = sp.csc_matrix((val, (ii, jj)), shape=(self.size, self.size))
        self.approx = (change.T @ (g + g.T) @ change).tocsc()

    def expand(self, coef):
        v = [0] * self.size
        assert len(coef) == len(self.cols)
        for c, col in zip(coef, self.cols):
            assert type(c) is int
            if c:
                for i, w in col:
                    v[i] += c * w
        return v

    def exact(self, v, u=None):
        """Integer intervals in units of rho/S. No floating-point coefficients."""
        poly = [0] * len(self.powers)
        for i, j, d, w in self.terms:
            if u is None:
                t = v[i] * v[j] * (1 if i == j else 2)
            else:
                t = v[i] * u[j] + (v[j] * u[i] if i != j else 0)
            poly[d] += w * t
        l = h = 0
        for x, (a, b) in zip(poly, self.powers):
            l += x * (a if x >= 0 else b)
            h += x * (b if x >= 0 else a)
        return l, h


class Search:
    def __init__(self, r, width, sign):
        global R, span, sym, counts
        R, span, sym = r, width, sign
        counts = [1]
        for m in range(1, 2 * (width + 2 * r) + 1):
            counts.append(counts[-1] + counts[max(0, m - r - 1)])
        self.sign = sign
        ops = list(basis())
        k = {(frozenset([0]), frozenset([d])): d for d in range(1, R + 1)}
        k.update({(b, a): -d for (a, b), d in k.items()})
        self.ktrial = [
            int(op == k) - int({pair: -v for pair, v in op.items()} == k) for op in ops
        ]
        n = self.n = len(ops)
        self.a = Form(ops + [k])
        self.g = Form(
            [comm(op, 1, 0) for op in ops] + [comm(op, 0, 1) for op in ops] + [k]
        )
        self.ak = self.a.expand([0] * n + [1])
        self.gk = self.g.expand([0] * (2 * n) + [1])
        self.z = self.a.exact(self.ak)[1]
        self.f = (self.a if sign < 0 else self.g).approx[:n, -1].toarray().ravel()
        print(f"R={R}, span={span}, transpose sign={sym}, {n} trials", flush=True)

    def trial(self, delta, eta):
        n = self.n
        g = self.g.approx
        m = g[:n, :n] + float(delta) * (g[:n, n : 2 * n] + g[n : 2 * n, :n])
        m += (
            float(delta) ** 2 * g[n : 2 * n, n : 2 * n]
            + float(eta) ** 2 * self.a.approx[:n, :n]
        )
        return [round(float(x) * 10**6) for x in sp.linalg.spsolve(m.tocsc(), self.f)]

    def rational(self, y, dl, dh):
        """1/(a+b*eta^2) lower bounds squared overlap / cost / Z throughout [dl,dh]."""
        a = self.a.expand(y + [0])
        b = self.g.expand(y + [0] * self.n + [0])
        c = self.g.expand([0] * self.n + y + [0])
        if self.sign < 0:
            overlap = self.a.exact(a, self.ak)[0]
        else:
            overlap = self.g.exact(b, self.gk)[0]
        assert overlap > 0

        def cost(d):
            v = [d.denominator * i + d.numerator * j for i, j in zip(b, c)]
            return F(self.g.exact(v)[1], d.denominator**2)

        scale = F(self.z, overlap**2)
        return scale * max(cost(dl), cost(dh)), scale * self.a.exact(a)[1]

    def bound(self, dl, dh, s):
        a, b = self.rational(self.trial((dl + dh) / 2, s), dl, dh)
        return s * s / (a + b * s * s) if self.sign < 0 else 1 - 1 / (a + b * s * s)


def contrast():
    lower = Search(1, 8, -1)
    upper = Search(2, 10, 1)
    for steps in (20, 40, 80):
        gaps = []
        for i in range(2 * steps // 5, 2 * steps):
            dl, dh = F(i, steps), F(i + 1, steps)
            gaps.append(lower.bound(dl, dh, F(1, 2)) - upper.bound(dl, dh, F(3, 4)))
        print(
            f"delta in [2/5,2], mesh 1/{steps}, minimum gap bound {float(min(gaps)):.9f}",
            flush=True,
        )
        if min(gaps) > F(1, 30):
            break
    assert min(gaps) > F(1, 30)
    d = F(1, 2)
    for s in (d, F(3, 4)):
        print(
            "delta=1/2, frequency",
            s,
            "lower R1, upper R2",
            *(round(float(x.bound(d, d, s)), 9) for x in (lower, upper)),
        )
    assert lower.bound(d, d, d) > F(659, 1000)
    assert upper.bound(d, d, d) < F(557, 1000)
    assert upper.bound(d, d, F(3, 4)) < F(62, 100)


def all_frequencies():
    lower = Search(1, 9, -1)
    upper = Search(2, 11, 1)
    d = F(1, 2)
    l, u = (x.bound(d, d, F(1, 4)) for x in (lower, upper))
    print("delta=1/2, frequency 1/4, lower R1, upper R2", float(l), float(u))
    assert l > F(1, 2) and u < F(485, 1000)

    def covers(y, z, lo, hi):
        a, b = lower.rational(y, d, d)
        c, e = upper.rational(z, d, d)
        # t/(a+bt) + 1/(c+et) > 1 after clearing denominators.
        assert a > 0 and b > 0 and c > 0 and e > 0
        p, q, r = a * (1 - c), c + b - b * c - a * e, e * (1 - b)
        if hi is None:
            # Exact current gives b=1, avoiding interval slack at infinity.
            assert y == lower.ktrial and b >= 1
            return 1 - a * e > 0 and p + (1 - a * e) * lo**2 > 0
        assert r <= 0
        return all(p + q * x * x + r * x**4 > 0 for x in (lo, hi))

    grid = list(map(F, ["1/4", "1/3", "1/2", "3/4", "1", "3/2", "2", "3", "4"]))
    for lo, hi in zip(grid, grid[1:]):
        mid = (lo + hi) / 2
        assert covers(lower.trial(d, mid), upper.trial(d, mid), lo, hi), (lo, hi)
    assert sum(map(abs, lower.ktrial)) == 1
    assert covers(lower.ktrial, upper.trial(d, F(4)), F(4), None)
    print("strict R1 > R2 at delta=1/2 for every frequency >= 1/4")


if __name__ == "__main__":
    print(sys.version.split()[0], np.__version__, scipy.__version__)
    contrast()
    all_frequencies()
