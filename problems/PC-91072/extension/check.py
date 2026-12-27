"""Deterministic checks of the wedge calculation. Requires Python 3 only."""
from collections import defaultdict
from decimal import Decimal as Dec, localcontext
from fractions import Fraction as F
from math import comb, factorial

v = (2, 1)
base = {(0, 0): F(1, 2), (1, 0): F(1, 8), (-1, 0): F(1, 8),
        (0, 1): F(1, 8), (0, -1): F(1, 8)}


def row(N, a):
    m = (a / N, a / N**2)
    b = F(1, 8*N**4)
    d = 2*b*N**2-m[0]*m[1]
    weights = {(2*N, N): b, (1, -1): d/2, (-1, 1): d/2}
    for i in range(2):
        q = F(1, 4)+m[i]**2-b*N**2*v[i]**2-d
        r = m[i]-b*N*v[i]
        for s in [-1, 1]:
            weights[s*(1-i), s*i] = (q+s*r)/2
    weights[0, 0] = 1-sum(weights.values())
    assert min(weights.values()) >= 0 and sum(weights.values()) == 1
    for i in range(2):
        assert sum(p*z[i] for z, p in weights.items()) == m[i]
        for j in range(2):
            cov = sum(p*(z[i]-m[i])*(z[j]-m[j]) for z, p in weights.items())
            assert cov == F(int(i == j), 4)
    assert weights[2*N, N]*((2*N)**2+N**2)**2 == F(25, 8)


def D(x, y):
    return x*y*(x*x-y*y)


def Q(x, y):
    return y*(x-y)


def inside(x, y):
    return x > y > 0


def marked(n, N):
    # Insert at most one exceptional step, with its mass factored out.
    state = {(2, 1, False): F(1)}
    for _ in range(n):
        new = defaultdict(F)
        for (x, y, seen), weight in state.items():
            for (a, b), p in base.items():
                if inside(x+a, y+b):
                    new[x+a, y+b, seen] += weight*p
            if not seen:
                new[x+2*N, y+N, True] += weight
        state = new
    survival = sum(p for (x, y, seen), p in state.items() if not seen)
    moment = sum(p*D(x, y) for (x, y, seen), p in state.items() if seen)
    return survival, moment


def reflection(a, N):
    x, y = a, a/N

    def sinh(z):
        return (z.exp()-(-z).exp())/2

    det = sinh(8*x)*sinh(4*y)-sinh(4*x)*sinh(8*y)
    return 4*(-8*x-4*y).exp()*det/(1024*D(x, y))


def limit(a):
    return (1-(-8*a).exp())/(8*a)*((1-(-4*a).exp())/(4*a))**2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for k in range(2, 14):
        N = 4**k
        for a in (F(1, N), F(1, 16), F(1, 4), F(1), F(2**k, 4)):
            row(N, a)
    print("60 exact row checks passed. Escaping fourth moment = 25/8.")
    for x in range(2, 30):
        for y in range(1, x):
            for poly, drift in ((D, 0), (Q, F(-1, 4))):
                expected = sum(p*poly(x+a, y+b) for (a, b), p in base.items())
                assert expected == poly(x, y)+drift
    print("Discrete polynomial identities passed at 406 sites.")
    truncated = F(0)
    for n in range(1, 9):
        truncated += marked(n-1, 32)[0]
        # For these N no marked path can exit after the mark.
        # The polynomial in N has degree <= 4, so extract its top coefficient.
        coef = sum((-1)**k*comb(4, k)*marked(n, 32+k)[1]
                   for k in range(5))/factorial(4)
        assert coef == D(*v)*truncated
        print(f"n={n}  marked coefficient / D(v) = E[tau min n] = {truncated}")
    with localcontext() as ctx:
        ctx.prec = 90
        for a in (Dec(1)/16, Dec(1)/4, Dec(1)):
            L = limit(a)
            error = abs(reflection(a, 2**40)-L)
            assert error < Dec("1e-10")
            print(f"rho={a}  factor={1+L/2:.12f}  reflection error={error:.3e}")
