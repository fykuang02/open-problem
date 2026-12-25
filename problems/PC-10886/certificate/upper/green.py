"""Independent heat-kernel verification of the five Green-integral enclosures.

Python 3.10+, standard library. Read green.md for the estimates. No imports
from the shell certificate, numerical quadrature or tabulated constants.
"""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, factorial, isqrt

T, N, R = 81, 900, 27
D = 10**18


def floor_frac(a):
    return a.numerator // a.denominator


def pi_bounds():
    def atan(q):
        a = sum(F((-1) ** k, (2 * k + 1) * q ** (2 * k + 1)) for k in range(40))
        return a, a + F(1, 81 * q**81)

    a, b = atan(5)
    c, d = atan(239)
    return 16 * a - 4 * d, 16 * b - 4 * c


def long_time():
    lo, hi = pi_bounds()
    unit = 10**46
    root_lo = F(isqrt(floor_frac(lo * unit**2)), unit)
    root_hi = F(1 + isqrt(floor_frac(hi * unit**2)), unit)
    assert 3 < lo < hi < 4 and root_lo**2 < lo and root_hi**2 > hi
    assert isqrt(T) ** 2 == T
    pref_lo = 1 / (4 * isqrt(T) * hi * root_hi)
    pref_hi = 1 / (4 * isqrt(T) * lo * root_lo)

    # The normalized one-dimensional expansions are in powers of T/t.
    d = [F(1)]
    for j in range(R + 4):
        d.append(d[-1] * F(2 * j + 1, 2))
    coeff = []
    for m in range(5):
        a = [F() for _ in range(R + m)]
        for j in range(R):
            b = F(comb(2 * j, j), 4**j)
            for i in range(m + 1):
                a[i + j] += b * comb(m, i) * (-2) ** i * d[i + j] / (4 * T) ** (i + j)
        assert sum(map(abs, a)) < 2
        coeff.append(a)
    assert (R + 4) < 2 * T
    eps = 2 * d[R] / (4 * T) ** R + (4 * isqrt(T) + 32 * R) * F(3, 8) ** T
    assert eps < F(1, 10**29)
    error = 27 * eps * pref_hi

    @cache
    def pair(a, b):
        p = [F() for _ in range(len(coeff[a]) + len(coeff[b]) - 1)]
        for i, x in enumerate(coeff[a]):
            for j, y in enumerate(coeff[b]):
                p[i + j] += x * y
        return p

    def tail(m):
        a, b, c = m
        v = sum(
            x * y / (2 * i + 2 * j + 1)
            for i, x in enumerate(pair(a, b))
            for j, y in enumerate(coeff[c])
        )
        assert v > 0
        return v * pref_lo - error, v * pref_hi + error

    return tail


def short_time():
    x = 6 * T
    fact = factorial(N)
    # ps[n] = N! * sum_{j<=n} x^j / j!.
    ps = [fact]
    term = fact
    for j in range(1, N + 1):
        term, rem = divmod(term * x, j)
        assert rem == 0
        ps.append(ps[-1] + term)
    assert term == x**N and N + 2 > x
    beyond = F(term * x * (N + 2), (N + 1) * (N + 2 - x))
    error = T * (term + beyond) / ps[N]
    assert error < F(1, 10**50)

    # Integer moments for multi-indices containing only zeros and ones.
    base = [[int(j == 0)] for j in range(4)]
    for n in range(1, N + 5):
        for j in range(4):
            a = (3 - j) * base[j + 1][n - 1] if j < 3 else 0
            b = 4 * j * base[j - 1][n - 1] if j else 0
            val, rem = divmod(n * (a + b), n + j)
            assert rem == 0
            base[j].append(val)

    @cache
    def moment(m):
        a, b, h = m
        if h <= 1:
            return base[sum(m)]
        p = h - 1
        prior = lambda j: moment(tuple(sorted((a, b, j))))
        u, v = prior(p - 1), prior(p)
        w = prior(p - 2) if p > 1 else None
        out = []
        for n in range(N + 5 - sum(m)):
            cross = 4 * (p - 1) * w[n + 1] if w is not None else 0
            q, rem = divmod(cross - p * v[n + 1], n + 1)
            assert rem == 0
            out.append(4 * u[n] + q)
        return out

    def portion(m):
        vals = moment(m)
        z = 0
        for n in range(N):
            assert 0 <= vals[n] <= (2 ** sum(m)) * 6**n
            z = 6 * z + vals[n] * (ps[N] - ps[n])
        t = F(z, (2 ** sum(m)) * 6**N * ps[N])
        return t, t + error

    return portion


def tests():
    # Build Qiu Table 4 independently, in the monomial basis X^a Y^b Z^c.
    O, X, Y, Z = (0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)

    def row(left, right, linear):
        return [{O: 1, X: left}, {O: 1, Y: right}, linear, linear]

    p = {
        O: -1653,
        X: -613,
        Y: -613,
        Z: -613,
        (2, 0, 0): 609,
        (0, 2, 0): 609,
        (0, 0, 2): 609,
        (1, 1, 0): 1159,
        (1, 0, 1): 1159,
        (0, 1, 1): 1159,
    }
    yield 29, row(1, 1, {O: 2126, X: -119, Y: -119, Z: 2110}), 63936016, 80969192552320727
    yield 32, [p, p], 70605774, 6860377629124312
    yield 33, row(-1, -1, {O: 1722, X: 1417, Y: 1417, Z: 1421}), 59587922, 6673088821306827
    yield 35, row(1, -1, {O: 1772, X: 1322, Y: 1479, Z: 1387}), 64763232, 24027497160169481
    yield 69, row(1, 1, {O: 2090, X: -330, Y: -330, Z: 2101}), 49871844, 83985141451046847


def main():
    if not __debug__:
        raise SystemExit("Enable Python assertions")
    head, tail = short_time(), long_time()

    @cache
    def integral(m):
        a, b = head(m)
        c, d = tail(m)
        return a + c, b + d

    for i, factors, norm, target in tests():
        terms = defaultdict(int)
        for path in product(*(f.items() for f in factors)):
            powers = [0] * 3
            coeff = 1
            for v, w in path:
                powers = [x + y for x, y in zip(powers, v)]
                coeff *= w
            terms[tuple(sorted(powers))] += coeff
        assert sum(map(abs, terms.values())) == norm
        lo = hi = F()
        for m, coef in terms.items():
            a, b = integral(m)
            lo += coef * (a if coef >= 0 else b)
            hi += coef * (b if coef >= 0 else a)
        lo, hi = lo / norm, hi / norm
        assert hi - lo < F(1, 10**29)
        assert F(target - 1, D) < lo <= hi < F(target, D)
        print(i, "floor(10^25 J) =", floor_frac(10**25 * lo), "upper numerator at 10^18 =", target)
        assert floor_frac(10**25 * lo) == floor_frac(10**25 * hi)
    print("PASS. All five rational enclosures checked independently.")


if __name__ == "__main__":
    main()
