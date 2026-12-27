"""Enclose the first weak-trap derivatives by outward integer arithmetic."""
from math import isqrt
from fractions import Fraction

S = 10**30


class Box:
    __slots__ = ("l", "u")

    def __init__(self, l, u):
        assert l <= u
        self.l, self.u = l, u

    def __add__(x, y):
        return Box(x.l + y.l, x.u + y.u)

    def __sub__(x, y):
        return Box(x.l - y.u, x.u - y.l)

    def __mul__(x, y):
        v = (x.l * y.l, x.l * y.u, x.u * y.l, x.u * y.u)
        return Box(min(v) // S, -(-max(v) // S))

    def __truediv__(x, y):
        assert y.l > 0
        return x * Box(S*S // y.u, -(-S*S // y.l))

    def root(x):
        assert x.l >= 0
        return Box(isqrt(x.l * S), isqrt(x.u * S) + 1)

    def show(x):
        return f"[{x.l * 10000 // S}, {-(-x.u * 10000 // S)}]"


def num(n, den=1):
    return Box(n*S // den, -(-n*S // den))


one, two, zero = num(1), num(2), num(0)


def data(r, h):
    # r is an exact decimal. Isolate r^(1/3).
    lo, hi = 0, S
    assert r.l == r.u
    while hi - lo > 1:
        j = (lo+hi)//2
        if j**3 <= r.l*S*S:
            lo = j
        else:
            hi = j
    a = Box(lo, hi)
    s = (one-a*a).root()
    d = h-s*s*s
    assert d.u < 0 and h.l > 0

    def diff(j):
        b = Box(j, j)
        return (r/b-one)*(one-b*b).root()-d

    lo, hi = r.l, a.l
    assert diff(lo).l > 0 and diff(hi).u < 0
    for _ in range(65):
        j = (lo+hi)//2
        value = diff(j)
        if value.l > 0:
            lo = j
        elif value.u < 0:
            hi = j
        else:
            break
    b = Box(lo, hi)
    z = (one-b*b).root()
    p = r/b
    lam = p-b*b
    c = (p*(one-p)).root()
    assert lam.l > 0 and lam.u < S and c.l > S//5
    return s, b, z, lam, c


def exp_step(N):
    # Odd and even truncations of exp(-1/N).
    t = sm = Fraction(1)
    for j in range(1, 12):
        t /= -j*N
        sm += t
    upper = sm - t/(12*N)
    return Box(int(sm*S), int(upper*S)+1)


def verify(ir, ih, N=512, L=28):
    r, h = num(ir, 100), num(ih, 100)
    s, b, z, lam, c = data(r, h)
    k = lam.root()
    step = exp_step(N)
    v = one
    A = B = C = zero
    for i in range(N*L):
        nxt = v*step
        e = Box(nxt.l, v.u)
        v = nxt
        u = Box(i*S // N, -(-(i+1)*S // N))
        den = two*b*z*e + c*(one+e*e)
        t = two*lam*e/den
        w = two*t*(b+z*t)/(one+t*t)
        dp = two*k*t*c*(one-e*e)/(den*(one+t*t))
        W = dp*dp
        factor = Box(S-S//500, S+S//500)  # -chi in [0.998, 1.002]
        F = (factor-z)*w+w*w/two-two*W
        A = A+W
        B = B+F
        C = C+u*u*F
    # |F| and W <= 64 exp(-u) on the remaining half-line.
    assert v.u < S//100
    tail = Box(-64*v.u, 64*v.u)
    E = (A/num(N)+tail)*two/k
    I0 = (B/num(N)+tail)*two/k
    I2 = (C/num(N)+tail*num(L*L+2*L+2))*two/(k*lam)
    normalized = E*(s*s*s).root().root()/(two*h*h.root().root())
    print(ir, ih, normalized.show(), (I0/E).show(), (I2/E).show())
    assert I0.l > 0
    if (ir, ih) == (30, 6):
        assert I2.l > 0
    else:
        assert I2.u < 0


if __name__ == "__main__":
    print("-chi in [0.998, 1.002]")
    print("100r 100h   10^4 times intervals for normalized barrier, I0/E, I2/E")
    for ir, ih in [(10, 6), (30, 6), (30, 15)]:
        verify(ir, ih)
