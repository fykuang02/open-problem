"""Finite determinant convention and exact contour arithmetic for PC-90794."""
from itertools import combinations, permutations
from math import prod
import sympy as sp

x, y, z = sp.symbols("x y z")
sigma = sp.Rational(1, 8)


def M(u):
    return 1/(u**2*(u**2-sp.Rational(1, 4)))


def P(u):
    return u**2/(u**2-1)


def logP(u):
    return -2/(u*(u**2-1))


def close(f, u):
    # Variables not integrated yet lie on the common vertical line.
    f = sp.factor(f)
    top, bot = sp.fraction(f)
    assert sp.degree(bot, u)-sp.degree(top, u) >= 2
    residues = []
    for d, n in sp.factor_list(bot)[1]:
        if u not in d.free_symbols:
            continue
        assert sp.degree(d, u) == 1
        t = sp.cancel(-d.subs(u, 0)/sp.diff(d, u))
        assert u not in t.free_symbols
        assert sp.Poly(t, x, y, z, domain=sp.QQ).total_degree() <= 1
        real = t.subs({x: sigma, y: sigma, z: sigma})
        assert real != sigma
        if real > sigma:
            continue
        rest = sp.cancel(f*(u-t)**n)
        res = sp.diff(rest, u, n-1).subs(u, t)/sp.factorial(n-1)
        residues.append(sp.factor(res))
    r = sp.factor(sum(residues))
    print("closing", u, "left poles", len(residues), "variables left", sorted(map(str, r.free_symbols)))
    return r


def finite(roots, c):
    n = len(roots)
    p = sp.Matrix(roots)
    X = p/c
    kernel = sp.Matrix(n, n, lambda i, j: 2*c/(c**2+(p[i]-p[j])**2))
    G = n*sp.eye(n) + sp.diag(*list(kernel*sp.ones(n, 1))) - kernel
    lhs = sp.Integer(0)
    for inds in combinations(range(n), 3):
        H = G.copy()
        for k, col in enumerate(inds):
            H[:, col] = sp.Matrix([v**k for v in p])
        d = [p[j]-p[i] for i, j in combinations(inds, 2)]
        lhs += 36*prod(a/(a*a+c*c) for a in d)*H.det()/G.det()
    # Independently construct the stopped-chain transition matrix.
    T = sp.Matrix(n, n, lambda i, j: 1/(n*(1+(X[i]-X[j])**2)))
    T += sp.diag(*list(sp.ones(n, 1)-T*sp.ones(n, 1)))
    theta = 2/(c+2)
    R = (1-theta)*(sp.eye(n)-theta*T).inv()
    assert R*sp.ones(n, 1) == sp.ones(n, 1)
    dressed = R*sp.Matrix(n, 3, lambda i, k: X[i]**k)
    rhs = sp.Integer(0)
    for inds in permutations(range(n), 3):
        d = [X[j]-X[i] for i, j in combinations(inds, 2)]
        rhs += 6*prod(a/(1+a*a) for a in d)*dressed.extract(inds, [0, 1, 2]).det()/n**3
    assert lhs == rhs
    print("rational determinant check", n, "c", c, "passed")


def main():
    for roots in [(-1, 0, 1), (-3, -1, 1, 3), (-7, -2, 0, 2, 7)]:
        for c in [sp.Rational(1, 2), sp.Rational(8, 3)]:
            finite(roots, c)
    assert close(M(x), x) == -4
    U = M(x)*M(y)*P(x)*P(y)*P(x-y)
    A = close(close(U, x), y)
    H = close(close(U*(4+8/(1-x**2)-4*logP(x)), x), y)
    B = close(close(close(M(x)*M(y)*M(z)*P(x-y)*P(y-z)*P(z-x), x), y), z)
    print("A H B", A, H, B)
    print("coefficients", 18*A, 18*H+6*B)
    assert 18*A == sp.Rational(32, 15)
    assert 18*H+6*B == -sp.Rational(512, 45)


if __name__ == "__main__":
    main()
