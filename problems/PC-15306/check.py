"""Exact polynomial checks for the spherical V3 interaction."""
from itertools import combinations
from math import comb
from fractions import Fraction as F
import sympy as s

z, d = s.symbols("z d")
e2, e3 = -z*z/3-d*d/4, -2*z**3/27+z*d*d/6
ratios = {}
for degree, term in [(0, 1), (2, e2), (3, e3), (4, e2**2), (5, e2*e3)]:
    poly = s.expand((z*z-d*d/4)*term)
    ratio = s.cancel(z*z*poly.coeff(d, 2)/poly.coeff(d, 0))
    ratios[degree] = ratio
    r = degree+2
    for flux in (8, 11, 14, 17):
        assert ratio != -s.Rational(r*(r-1), 8*(2*flux-3))
print("triple degree: spherical cubic/linear coefficient ratio", ratios)


def pair_blocks(n):
    target = n-3
    blocks = {}
    for total in range(2*n+1):
        states = list(range(max(0, total-n), min(n, total)+1))
        M = s.zeros(len(states))
        for j, a in enumerate(states):
            b = total-a
            m = n-total
            M[j, j] = m*(m+1)+a*(n-a+1)+b*(n-b+1)
            if a and b < n:
                M[j-1, j] = a*(n-b)
            if b and a < n:
                M[j+1, j] = b*(n-a)
        I = s.eye(len(states))
        P = I
        for spin in range(n+1):
            if spin != target:
                P = P*(M-spin*(spin+1)*I)/(target*(target+1)-spin*(spin+1))
        assert P*P == P
        assert P.trace() == int(abs(n-total) <= target)
        for a in states:
            if a < total-a:
                image = P[:, states.index(a)]-P[:, states.index(total-a)]
                blocks[a, total-a] = [(c, total-c, image[i]) for i, c in enumerate(states)
                                      if c < total-c and image[i]]
    return blocks


def test(N):
    n = 3*N-7
    blocks = pair_blocks(n)
    words = [w for w in combinations(range(n+1), N) if 2*sum(w) == n*N]
    D = len(words)
    lookup = {w: i for i, w in enumerate(words)}
    H = s.zeros(D)
    for j, w in enumerate(words):
        for a, b in combinations(w, 2):
            rest = [i for i in w if i not in (a, b)]
            for c, e, val in blocks[a, b]:
                if c in rest or e in rest:
                    continue
                u = tuple(sorted([*rest, c, e]))
                sign = (-1)**(w.index(a)+w.index(b)+u.index(c)+u.index(e))
                H[lookup[u], j] += sign*val
    weights = [s.prod(F(1, comb(n, a)) for a in w) for w in words]
    G = s.diag(*weights)
    assert G*H == H.T*G
    x = s.Symbol("x")
    A = (1+comb(N, 2))*s.eye(D)-H
    p = s.Poly(A.charpoly(x).as_expr(), x, domain=s.QQ)
    assert p.degree() == D
    roots = p.intervals(eps=s.Rational(1, 10**6))
    assert sum(m for _, m in roots) == D
    (lo, hi), mult = roots[-1]
    assert hi < 1+comb(N, 2) and mult == 1
    print("N", N, "flux", n, "sector size", D, "lowest energy interval",
          1+comb(N, 2)-hi, 1+comb(N, 2)-lo)
    if N == 5:
        # Verify the cycle expansion by exact Newton sums.
        power, traces, coeff = s.eye(D), [None], [s.Integer(1)]
        for k in range(1, D+1):
            power = power*A
            traces.append(power.trace())
            coeff.append(-sum(traces[j]*coeff[k-j] for j in range(1, k+1))/k)
        assert coeff == p.all_coeffs()
        # Horner application of p(x)/(x-t) at a formal variable t.
        V, f = s.eye(D), x*0+1
        for j in range(1, D):
            f = x*f+coeff[j]
            V = A*V+s.eye(D)*f
        assert ((A-x*s.eye(D))*V+p.as_expr()*s.eye(D)).applyfunc(s.expand) == s.zeros(D)
        print("Newton cycle coefficients and formal quotient identity passed")


for N in (5, 6):
    test(N)
