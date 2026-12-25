"""Exact feasible point for the nine-observable spectral relaxation only.

Inputs: obstruction_data.py and verify_six.py. Python 3.10+, standard library.
No implication for attainability in the interacting lattice Gibbs state.
"""
from fractions import Fraction as F
from math import comb
from verify_six import blocks, residual_terms
from obstruction_data import VECTORS, MIX, POLY

TARGET = F(27, 20)


def require(condition):
    if not condition:
        raise ArithmeticError("Inconsistent obstruction data")


def integral(k):
    # Average of u**k for u=epsilon/4.
    return F(comb(k, k//2)**2, 4**k) if k % 2 == 0 else F(0)


def fix(weights, rows, rhs, free):
    """Solve the selected square system, keeping all other values."""
    n = len(rows)
    require(len(free) == n == len(rhs))
    a = [[F(row[j]) for j in free] +
         [y - sum(w*t for j, (w, t) in enumerate(zip(weights, row)) if j not in free)]
         for row, y in zip(rows, rhs)]
    for i in range(n):
        j = next(k for k in range(i, n) if a[k][i])
        a[i], a[j] = a[j], a[i]
        a[i] = [v / a[i][i] for v in a[i]]
        for k in range(n):
            if i != k:
                a[k] = [v - a[k][i]*t for v, t in zip(a[k], a[i])]
    for j, row in zip(free, a):
        weights[j] = row[-1]
    for row, y in zip(rows, rhs):
        require(sum(w*t for w, t in zip(weights, row)) == y)


def local_point():
    # A real physical vector is S*v divided by its norm. Integer blocks
    # are 8*S*O*S, S=(sqrt(20))**N_d, in the verify_six basis.
    def forms(z, bound):
        matrices = dict(blocks(residual_terms(z, bound)))
        values = []
        for key, v in VECTORS:
            mat = matrices[key]
            require(len(v) == len(mat))
            values.append(sum(t*sum(x*y for x, y in zip(v, row))
                              for t, row in zip(v, mat)))
        return values

    norms = forms([0]*9, 1)
    require(min(norms) > 0)
    rows = []
    for i in range(9):
        numerator = forms([-int(i == j) for j in range(9)], 0)
        rows.append([F(a, n) for a, n in zip(numerator, norms)])
    dist = [F(0)]*4 + [F(x, 100000) for x in MIX]
    require(len(dist) == len(norms))
    sums = [l + 4*(k-p) for l, k, p in zip(rows[8], rows[0], rows[1])]
    fix(dist, [[1]*len(dist), rows[0], rows[5], sums], [1, TARGET, 0, 0], range(4))
    require(min(dist) > 0)
    print("Local weights, shown rounded", [round(float(v), 7) for v in dist])
    return [sum(w*t for w, t in zip(dist, row)) for row in rows]


def positive_moments(local):
    k, p, q, r, b, delta, m, s, ell = local
    require(k == TARGET and delta == 0 and ell == -4*(k-p))
    nu = [[F(t, 100000) for t in row] for row in POLY]
    h = nu.pop()
    d = len(h)-1
    require(d == 5 and len(nu) == 5 and all(len(row) == d+1 for row in nu))
    basis = [[integral(i+j) for i in range(d+1)] for j in range(4)]
    fix(nu[0], [basis[1], basis[3]], [k/4, s/64], [1, 3])
    fix(nu[1], [basis[0], basis[2]], [-q, m/16], [0, 2])
    fix(nu[2], [basis[1]], [p/4], [1])
    fix(nu[3], [basis[0]], [3*k/4-p/4-q], [0])
    fix(h, [basis[0]], [(b-4*r+12)/8], [0])
    mu = [[F(0)]*(d+1) for _ in range(4)] + [h]
    mu[0][0] = mu[2][0] = F(1)
    mu[3][1] = r-1
    require(all(not v for i, row in enumerate(nu) for j, v in enumerate(row)
                if (i+j) % 2 == 0))
    require(all(not v for i, row in enumerate(mu) for j, v in enumerate(row)
                if (i+j) % 2 == 1))
    # Explicit Bernstein tests for both signs over the complete band.
    count = 0
    parts = 6
    for side in (-1, 1):
        polynomials = [[u+side*v for u, v in zip(row, other)]
                       for row, other in zip(mu, nu)]
        for t in range(-parts, parts):
            for j in range(d+1):
                # Degree-d Bernstein coefficient j under u=(t+z)/parts.
                c = [sum(F(comb(i, a)*t**(i-a)*comb(j, a), parts**i*comb(d, a))
                         for a in range(min(i, j)+1)) for i in range(d+1)]
                a, g, h2, f, e = [sum(x*y for x, y in zip(c, row))
                                  for row in polynomials]
                require(a > 0 and a*h2 > g*g)
                require(a*h2*e + 2*g*h2*f > h2**3 + a*f*f + e*g*g)
                count += 1
    print("Strictly positive 3x3 Hankel coefficient matrices", count)


if __name__ == "__main__":
    point = local_point()
    positive_moments(point)
    print("Exact feasible kinetic moment", point[0])

