"""Integer row sums for the H6 angular densities. No data or external modules.

Each matrix is a list of columns. A column is a dictionary of output
occupations and their signed integer coefficients, with zeros removed.
"""
from fractions import Fraction
from itertools import product

ORIGIN = (0, 0)
AXES = [(1, 0), (0, 1)]


def require(value):
    if not value:
        raise ArithmeticError("angular check failed")


def add(p, q):
    return (p[0] + q[0], p[1] + q[1])


def minus(q):
    return (-q[0], -q[1])


def overlaps(sites, direction):
    # All positive-direction bonds intersecting the given set.
    return sorted({(x, add(x, direction)) for x in sites} |
                  {(add(y, minus(direction)), y) for y in sites})


def accumulate(col, i, v):
    new = col.get(i, 0) + v
    if new:
        col[i] = new
    elif i in col:
        del col[i]


def matrix(sites, bond, kind):
    require(2 <= len(sites) <= 4)
    require(kind in ('B', 'J', 'inner', 'outer'))
    l, r = (2 * sites.index(x) for x in bond)
    mat = []
    for k in range(1 << (2 * len(sites))):
        col = {}
        if kind == 'inner':
            # Both on-site interactions on the base bond.
            doubles = sum(((k >> t) & 3) == 3 for t in [l, r])
            accumulate(col, k, 8 * doubles)
        for spin in (0, 1):
            left, right = l + spin, r + spin
            factor = -1
            if kind == 'B':
                factor = ((k >> (r + 1 - spin)) & 1) - ((k >> (l + 1 - spin)) & 1)
            for dest, src, current in [(left, right, 1), (right, left, -1)]:
                if ((k >> dest) & 1) or not ((k >> src) & 1):
                    continue
                middle = range(min(dest, src) + 1, max(dest, src))
                sign = (-1) ** sum((k >> t) & 1 for t in middle)
                coeff = current if kind == 'J' else factor
                accumulate(col, k ^ (1 << dest) ^ (1 << src), sign * coeff)
        mat.append(col)
    return mat


def comm(a, b):
    require(len(a) == len(b))
    out = [{} for _ in a]
    for x, y, sign in [(a, b, 1), (b, a, -1)]:
        for j, col in enumerate(y):
            for t, v in col.items():
                for i, u in x[t].items():
                    accumulate(out[j], i, sign * u * v)
    return out


def bound(a):
    require(all(a[i].get(j, 0) == v for j, col in enumerate(a) for i, v in col.items()))
    return max(sum(abs(v) for v in col.values()) for col in a)


def sums(m, n):
    base = (ORIGIN, n)
    p = d = 0
    for other in overlaps(base, m):
        sites = sorted(set(base + other))
        p += bound(comm(matrix(sites, other, 'B'), matrix(sites, base, 'J')))
    bonds = [bond for axis in AXES for bond in overlaps(base, axis)]
    require(len(set(bonds)) == len(bonds) == 7 and base in bonds)
    for h in bonds:
        for other in overlaps(set(base + h), m):
            sites = sorted(set(base + h + other))
            hpart = matrix(sites, h, 'inner' if h == base else 'outer')
            hb = comm(hpart, matrix(sites, base, 'B'))
            d += bound(comm(matrix(sites, other, 'B'), hb))
    return p, d


def check():
    values = [sums(m, n) for m, n in product(AXES, AXES)]
    require(values == [(12, 224), (8, 208), (8, 208), (12, 224)])
    print('Row sums for (P, M) in order 11,12,21,22', values)
    a = Fraction(160, 4096)
    total = 2 + 2*a*sum(p for p, d in values) + a*a*sum(d for p, d in values)
    print('Angular norm sum <=', total)
    lam, t0 = Fraction(2001, 2000), Fraction(24983, 100000)
    require(total == Fraction(3299, 512))
    theta = Fraction(99, 100)**2
    require(lam**2 * total / (128*t0) < theta/4)
    require(Fraction(319, 1000) * Fraction(22, 7)**2 / 64 < theta/4)
    require(Fraction(22, 7) * Fraction(6, 5) / 4 < 1)
    print('PASS  both angular margins with retained fraction >= (99/100)^2')


if __name__ == '__main__':
    check()
