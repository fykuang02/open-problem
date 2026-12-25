"""Exact polynomial part of the PC-4354 H6 certificate. Python 3.10+.

All input numbers are integers. The polynomial uses u=e/4 and x=X.
The four lists give Chebyshev coefficients in increasing even or odd
degree, scaled by SCALE. H is corrected below by an exact multiple of u.
"""
from fractions import Fraction as F
from math import comb, factorial, lcm

SCALE = 100_000_000
Z = [8121877, 12228810, -1748464, 740401, 1036487, 5825330, -1951773,
     2437282, -1634599]
BOUND = 61270000
TAU = 4457020
U = [114671486, 41971616, -30943525, 10742086, -4839474, 3412728, -1753582,
     1684737, -811260, 986736, -418328, 623612, -183120, 404522]
V = [20289211, 5642342, -1896421, 1191121, -588930, 709380, -385816,
     549171, -285907, 443268, -274623, 259877, -243680, -84432]
W = [2499190, 1717408, 4270458, -543101, 877630, -35022, 647960,
     78263, 382031, 122536, 187406, 356019, -60913, 901250]
H = [-489443, -1590749, 485688, -269151, 215624, -110894, 145164, -74087,
     103961, -62954, 93042, -38328, 92270, 54495]


def add(*ps):
    out = {}
    for p in ps:
        for ij, v in p.items():
            out[ij] = out.get(ij, 0) + v
    return {ij: v for ij, v in out.items() if v}


def mul(a, b):
    out = {}
    for (i, j), v in a.items():
        for (k, l), w in b.items():
            ij = (i+k, j+l)
            out[ij] = out.get(ij, 0) + v*w
    return out


def times(k, *ps):
    a = {(0, 0): k}
    for p in ps:
        a = mul(a, p)
    return a


one, u, x = times(1), {(1, 0): 1}, {(0, 1): 1}
e = times(4, u)
y = add(times(4, x, x), mul(e, x), times(-4))


def cheb(coeff, parity):
    t = [one, u]
    for i in range(2, 2*len(coeff)):
        t.append(add(times(2, u, t[-1]), times(-1, t[-2])))
    return add(*(times(w, p) for w, p in zip(coeff, t[parity::2])))


def band(p):
    out = F(0)
    for (i, j), v in p.items():
        if j:
            raise ValueError("Band average requires a polynomial in u alone")
        if i % 2 == 0:
            out += v * F(comb(i, i//2)**2, 4**i)
    return out


def certificate():
    # Coefficients are left in units of 1/SCALE.
    k, p, q, r, b, delta, m, s, ell = Z
    a, v, w, h = cheb(U, 0), cheb(V, 1), cheb(W, 0), cheb(H, 1)
    h = add(h, times(r-band(mul(e, h)), u))
    if band(mul(e, h)) != r:
        raise ValueError("The spectral moment coefficient is inconsistent")
    majorant = add(a, mul(v, x), times(1, w, add(mul(x, x), times(-1))),
                   mul(h, mul(x, y)), times(F(b, 2), y, y))
    signed = add(times(SCALE-k+4*ell-3*TAU, e), times(-p-4*ell, e, x, x),
                 times(q, x), times(-m, e, e, x), times(-s, e, e, e),
                 times(TAU, x, y))
    if any(i+j & 1 for i, j in majorant) or any((i+j) % 2 == 0 for i, j in signed):
        raise ValueError("Parity check failed")
    return add(majorant, times(-1, signed)), (BOUND+2*b+band(a))/SCALE


def bernstein(p):
    # On [0,1]^2, output rows of Bernstein coefficients multiplied
    # by the same strictly positive integer.
    n = max(i for i, j in p)
    m = max(j for i, j in p)
    fac = lcm(*(F(z).denominator for z in p.values())) * factorial(n)*factorial(m)
    grid = [[0]*(m+1) for _ in range(n+1)]
    for (a, b), v in p.items():
        coeff = F(fac*v, comb(n, a)*comb(m, b))
        if coeff.denominator != 1:
            raise ValueError("Nonintegral scaling")
        for i in range(a, n+1):
            for j in range(b, m+1):
                grid[i][j] += coeff.numerator*comb(i, a)*comb(j, b)
    return grid


def split(row):
    # Midpoint subdivision via de Casteljau. Both halves are rescaled by 2**n.
    n = len(row)-1
    left, right = [], []
    for i in range(n+1):
        left.append(row[0] << (n-i))
        right.append(row[-1] << (n-i))
        row = [a+b for a, b in zip(row, row[1:])]
    return left, right[::-1]


def covers(grid, depth=0):
    if min(map(min, grid)) >= 0:
        return 1, depth
    if depth > 45 or min(grid[0][0], grid[0][-1], grid[-1][0], grid[-1][-1]) < 0:
        raise ValueError("Positivity could not be established")
    # Subdivide along the coordinate with larger adjacent variation.
    h = max(abs(a-b) for row in grid for a, b in zip(row, row[1:]))*(len(grid[0])-1)
    v = max(abs(a-b) for top, bottom in zip(grid, grid[1:])
            for a, b in zip(top, bottom))*(len(grid)-1)
    if v > h:
        grid = list(zip(*grid))
    left, right = zip(*(split(row) for row in grid))
    n1, d1 = covers(left, depth+1)
    n2, d2 = covers(right, depth+1)
    return n1+n2, max(d1, d2)


def verify_envelope():
    f, value = certificate()
    g = {}
    # u=2t-1, then x=+/-z or +/-1/z, with the latter multiplied by z**4.
    for (i, j), v in f.items():
        if j > 4:
            raise ValueError("Unexpected degree")
        for k in range(i+1):
            g[k, j] = g.get((k, j), 0) + v*comb(i, k)*2**k*(-1)**(i-k)
    for sign in (-1, 1):
        for tail in (False, True):
            grid = bernstein({(i, 4-j if tail else j): v*sign**j for (i, j), v in g.items()})
            leaves, depth = covers(grid)
            print(f"sign {sign:+d}, reciprocal {tail}, leaves {leaves}, depth {depth}")
    if value >= F(151, 100):
        raise ValueError("Radial bound failed")
    print("Exact radial coefficient", value, "< 151/100")
    print("Decimal approximation", float(value))


if __name__ == "__main__":
    verify_envelope()
