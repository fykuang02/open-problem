"""Exact small-chain tests for the localized TL edge vector. No dependencies."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb, cos, sqrt


def clean(mat):
    return {k: a for k, a in mat.items() if a}


def add(A, B, c=1):
    out = defaultdict(int, A)
    for k, v in B.items():
        out[k] += c*v
    return clean(out)


def tr(A):
    return {(b, a): v for (a, b), v in A.items()}


def mul(A, B):
    rows = defaultdict(list)
    for (b, c), v in B.items():
        rows[b].append((c, v))
    out = defaultdict(int)
    for (a, b), u in A.items():
        for c, v in rows[b]:
            out[a, c] += u*v
    return clean(out)


def bracket(A, B):
    return add(mul(A, B), mul(B, A), -1)


def inner(A, B):
    return sum(val*B.get(k, 0) for k, val in A.items())


def extend(A, N):
    return {(a+(c,), b+(c,)): v for (a, b), v in A.items() for c in range(N)}


def eye(L, N):
    return {(w, w): 1 for w in product(range(N), repeat=L)}


def bond(L, N, i):
    return {(w[:i]+(c, c)+w[i+2:], w): 1
            for w in product(range(N), repeat=L)
            if w[i] == w[i+1] for c in range(N)}


def ballot(L, n):
    if not 0 <= n <= L or (L-n) % 2:
        return 0
    k = (L-n)//2
    return comb(L, k) - (comb(L, k-1) if k else 0)


def probe(L, N, name):
    out = {}
    for w in product(range(N), repeat=L):
        if w[0] < 2:
            if name == 'Z':
                out[w, w] = 1-2*w[0]
            else:
                out[(1-w[0],)+w[1:], w] = 1
    return out


def rotation(L, N):
    # -i sum Y_i, a real antisymmetric matrix.
    return {(w[:i]+(1-a,)+w[i+1:], w): 1-2*a
            for w in product(range(N), repeat=L)
            for i, a in enumerate(w) if a < 2}


def build(N, maximum):
    d = [1, N]
    for _ in range(maximum+2):
        d.append(N*d[-1]-d[-2])

    def rho(n):
        return F(d[n-1], d[n]) if n else F(0)

    def beta(n):
        return F(d[n+1], (N*N-1)*d[n-1]) if n else F(0)

    def error(n):
        if n < 2:
            return N if not n else 2
        return N*(beta(n)+beta(n-1))/d[n]

    p = [eye(0, N), eye(1, N)]
    for n in range(1, maximum):
        u = extend(p[-1], N)
        e = bond(n+1, N, n-1)
        p.append(add(u, mul(mul(u, e), u), -rho(n)))

    # A branch W maps residual words to physical words, W^T W = scale p_n.
    branches = [(0, p[0], F(1))]
    prev = {}
    for L in range(1, maximum+1):
        new = []
        for n, W, scale in branches:
            up = extend(W, N)
            new.append((n+1, mul(up, p[n+1]), scale))
            if n:
                cup = {(w+(a, a), w): 1
                       for w in product(range(N), repeat=n-1) for a in range(N)}
                new.append((n-1, mul(up, cup), scale/rho(n)))
        branches = new
        ident, Z, X = {}, {}, {}
        for n, W, scale in branches:
            ident = add(ident, mul(W, tr(W)), 1/scale)
            if n:
                Z = add(Z, mul(mul(W, probe(n, N, 'Z')), tr(W)), 1/scale)
                X = add(X, mul(mul(W, probe(n, N, 'X')), tr(W)), 1/scale)
        assert ident == eye(L, N)
        assert tr(Z) == Z and tr(X) == X
        for i in range(L-1):
            assert not bracket(Z, bond(L, N, i))
        G = rotation(L, N)
        assert not add(bracket(G, Z), X, -2)
        assert not add(bracket(G, X), Z, 2)
        diff = add(Z, extend(prev, N), -1)
        norm = F(N, 2*N**L)
        b = norm*inner(Z, Z)
        h = norm*inner(Z, probe(L, N, 'Z'))
        inc = norm*inner(diff, diff)
        assert b == sum(ballot(L, n)*d[n]*beta(n) for n in range(L+1))/N**L
        assert h == sum((ballot(L-1, n-1)-rho(n)*rho(n+1)*ballot(L-1, n+1))
                        * d[n]*beta(n) for n in range(1, L+1))/N**L
        assert inc == F(1, N**L)*sum(ballot(L-1, n)*error(n) for n in range(L))
        assert inc <= 2*F(2, N)**(L-1)
        print(f"N={N} L={L} b={b} overlap={h} increment^2={inc} c^2={float(h*h/b):.9f}")
        prev = Z


def bounds(N):
    q = (N+sqrt(N*N-4))/2
    a = sqrt(2/N)
    length = 1
    while 2*N*sqrt(2)*a**length/(q*(1-a)) >= 0.002:
        length += 1
    cost = 2*sqrt(2)*N/(q*(1-a)**2)
    allowed = 1/(2000*cost)
    print(f"N={N} sufficient L={length} uniform cost={cost:.6f} "
          f"max delta+(8s^2+2s)|eps|={allowed:.6g}")


if __name__ == '__main__':
    build(3, 5)
    build(4, 4)
    for N in (3, 4, 5, 10):
        bounds(N)
    mass = 2*(0.788/sqrt(2)-0.002-1/200)**2
    assert mass > 0.60
    assert 0.6*cos(0.525)-0.4 > 0.11
    assert 0.6*cos(0.4)-0.4 > 0.15
    print(f"Conservative combined mass lower bound={mass:.8f}")
