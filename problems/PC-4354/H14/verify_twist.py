"""Finite diagnostics and rational annular integral bounds for TWIST.md.

Python 3.10 or later, standard library only. No assertions or floating point.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, factorial


def check(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def atan_bounds(n, count=8):
    # Alternating series for atan(1/n).
    check(count > 0 and count % 2 == 0, "even number of terms")
    low = sum(Q((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(count))
    k = 2*count+1
    return low, low + Q(1, k*n**k)


def annulus():
    # Machin's identity. tan(4 atan(1/5)) = 120/119.
    t = Q(120, 119)
    check((t-Q(1, 239))/(1+t/239) == 1, "Machin tangent")
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    lo, hi = Q(314159, 100000), Q(314160, 100000)
    check(lo < 16*a-4*d < 16*b-4*c < hi, "pi enclosure")
    u, v = lo*lo/2, hi*hi/2
    check(v < 6, "decreasing terms after j=1")
    lower = sum((u if j % 2 == 0 else -v)**j / (factorial(j)*factorial(j+1))
                for j in range(8))
    upper = sum((v if j % 2 == 0 else -u)**j / (factorial(j)*factorial(j+1))
                for j in range(9))
    check(lower < upper < 0, "disk average")
    w0, w1 = -lo*upper/(8-lo), -hi*lower/(8-hi)
    check(Q(626, 10000) < w0 < w1 < Q(627, 10000), "annular multiplier")
    f = Q(5, 6)
    check(f*(1-f)/16 == Q(5, 576), "limiting pair coefficient")
    check(Q(5, 576)*Q(626, 10000) > Q(23, 1000)**2, "square comparison")
    print("PASS annular w(0,2) in (626/10000, 627/10000), limiting sqrt(Q) > 23/1000")


def extrema():
    a, b = atan_bounds(5, 16)
    c, d = atan_bounds(239, 16)
    lo, hi = Q(3141592653589793238, 10**18), Q(3141592653589793239, 10**18)
    check(lo < 16*a-4*d < 16*b-4*c < hi, "fine pi enclosure")
    # (2R)^2 = 1/2. Square the upper bound on the chord integral.
    check(Q(1, 2)/(20*lo**2*(1-hi/8)**2) < Q(83, 1000)**2, "large frequencies")
    lengths = sorted({x*x+y*y for x in range(5) for y in range(x+1)
                      if 0 < x*x+y*y < 20})
    check(lengths == [1, 2, 4, 5, 8, 9, 10, 13, 16, 17, 18], "squared lengths")
    for n in lengths:
        u, v = n*lo**2/8, n*hi**2/8
        check(v < 30, "decreasing terms from r=4")
        lower = sum((u if r % 2 == 0 else -v)**r / (factorial(r)*factorial(r+1))
                    for r in range(28))
        upper = sum((v if r % 2 == 0 else -u)**r / (factorial(r)*factorial(r+1))
                    for r in range(29))
        check(lower < upper, "series enclosure")
        products = [-p*s/(8-p) for p in (lo, hi) for s in (lower, upper)]
        if n == 1:
            left, right = -Q(321838835345, 10**12), -Q(321838835344, 10**12)
        elif n == 5:
            left, right = Q(84285664414, 10**12), Q(84285664415, 10**12)
        else:
            left, right = -Q(12, 100), Q(83, 1000)
        check(left < min(products) <= max(products) < right, ("annular multiplier", n))
    print("PASS 11 squared lengths and chord tail, c-=w(1,0), c+=w(2,1)")
    print("PASS -321838835345 < 10^12 c- < -321838835344, 84285664414 < 10^12 c+ < 84285664415")


# Pairs of integers represent a+b*z with z=exp(4*pi*i/3), z^2=-1-z.
ROOTS = ((1, 0), (0, 1), (-1, -1))


def plus(dst, word, value):
    a, b = dst.get(word, (0, 0))
    dst[word] = (a+value[0], b+value[1])


def inner(left, right):
    # (a+b*conj(z))*(c+d*z).
    re = second = 0
    for word, (a, b) in left.items():
        c, d = right.get(word, (0, 0))
        re += a*c-b*c+b*d
        second += a*d-b*c
    return re, second


def field(vec, i, create):
    out = {}
    for word, (a, b) in vec.items():
        if bool(word & (1 << i)) == create:
            continue
        sign = (-1)**(word & ((1 << i)-1)).bit_count()
        out[word ^ (1 << i)] = (sign*a, sign*b)
    return out


def pair(vec, bond, create=False):
    # sqrt(2) times the bond operator or its adjoint, rightmost mode first.
    i, j = bond
    out = {}
    for a, b, sign in ((2*i, 2*j+1, 1), (2*i+1, 2*j, -1)):
        first, second = (a, b) if create else (b, a)
        result = field(field(vec, first, create), second, create)
        for word, (x, y) in result.items():
            plus(out, word, (sign*x, sign*y))
    return {word: w for word, w in out.items() if w != (0, 0)}


def singlets():
    # A 4 by 3 torus permits six disjoint dimers, five occupied singlets
    # and an exact nonreal phase on the three rows.
    V, D, M = 12, 6, 5
    dimers = [(i, i+1) for i in range(0, V, 2)]
    horizontal = [(i, i+1 if i % 4 != 3 else i-3) for i in range(V)]
    vertical = [(i, (i+4) % V) for i in range(V)]
    bonds = horizontal + vertical
    check(len(set(tuple(sorted(e)) for e in bonds)) == 2*V, "undirected bonds")
    state = {}
    for subset in combinations(dimers, M):
        phase = sum(i//4 for i, _ in subset) % 3
        part = {0: ROOTS[phase]}
        for e in subset:
            part = pair(part, e, create=True)
        for word, w in part.items():
            plus(state, word, w)
    norm = comb(D, M)*2**M
    check(inner(state, state) == (norm, 0), "Dicke norm")
    even = sum(1 << (2*i) for i in range(V))
    for word in state:
        check((word & even).bit_count() == ((word >> 1) & even).bit_count() == M,
              "balanced counts")
        check(not (word & (word >> 1) & even), "no double occupancy")
    removed = [field(state, i, False) for i in range(2*V)]
    for i, x in enumerate(removed):
        for j, y in enumerate(removed):
            check(inner(x, y) == (norm*M//V if i == j else 0, 0), "one-body matrix")
    vectors = {e: pair(state, e) for e in bonds}
    f, delta, gamma = Q(M, D), Q(M*(M-1), D*(D-1)), Q(M*(D-M), D*(D-1))
    check(f == delta+gamma and f == Q(5, 6), "counting")
    total = {}
    for e, x in vectors.items():
        check(x == pair(state, e[::-1]), "bond orientation")
        sign = 1 if e in horizontal else -1
        for word, (a, b) in x.items():
            plus(total, word, (sign*a, sign*b))
        for h, y in vectors.items():
            expected = (0, 0)
            if e == h:
                expected = (f if e in dimers else delta/4, 0)
            elif e in dimers and h in dimers:
                power = (h[0]//4-e[0]//4) % 3
                expected = tuple(gamma*a for a in ROOTS[power])
            # Each vector has the omitted factor 1/sqrt(2).
            check(tuple(Q(w, 2*norm) for w in inner(x, y)) == expected, "bond Gram")
    a, b = inner(total, total)
    P = Q(a, 2*norm*(2*V)**2)
    check(b == 0 and P == 7*delta/(32*V), "uniform pair norm")
    print("PASS 4x3 singlet test, 576 bond Gram entries, 576 one-body entries, P =", P)


if __name__ == "__main__":
    singlets()
    annulus()
    extrema()
