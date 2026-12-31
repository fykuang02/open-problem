"""Independent finite checks for the P3 response and edge bounds.

Run with python -B check_edge.py. Only the standard library is needed.
The domain is the 729 labelled four-spin models with exp(2 K_e) in
{1, 2, 7} on each of the six possible edges, at zero background field.
Identical absolute magnetization laws are checked once. For (1) we test
n=3,...,16 against a rational upper envelope. We also test both parts of
(8) at the first positive zero. This is a finite check. It cannot prove
the general inequalities, sharpness, or any thermodynamic limit.

Floating point gives trial angles and formats the report. All comparisons
that certify the bounds are rational, including the angle brackets.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import acos, factorial, isqrt, pi, prod


if not __debug__:
    raise RuntimeError("Assertions disabled. Run python -B check_edge.py without -O or -OO.")


L = 16


def magseries(m):
    """Formal division Z'/Z through h^(2L+1) from the law of |M|."""
    c = [F(1)] + [
        sum(p * x**(2*i) for x, p in m.items()) / factorial(2*i)
        for i in range(1, L+2)
    ]
    a = []
    for i in range(L+1):
        a.append(2*(i+1)*c[i+1] - sum(c[j]*a[i-j] for j in range(1, i+1)))
    return a


def arctan(x, n):
    return sum((-1)**j * x**(2*j+1) / (2*j+1) for j in range(n))


def cos_series(x, k):
    a = F(1)
    s = a
    for i in range(1, k+1):
        a *= -x*x/(2*i*(2*i-1))
        s += a
    return s


# Machin's formula with lower and upper alternating sums.
pl = F(3141592653589793, 10**15)
ph = F(3141592653589794, 10**15)
assert pl < 16*arctan(F(1, 5), 20) - 4*arctan(F(1, 239), 21)
assert ph > 16*arctan(F(1, 5), 21) - 4*arctan(F(1, 239), 20)


def b_bounds(A, B, C):
    """Bracket b=2 theta/pi at the largest root in cos(2 theta)."""
    # Z(i theta) = 4 A cos^2(2 theta) + 2 B cos(2 theta) + C - 2 A.
    disc = B*B - 4*A*(C-2*A)
    assert disc >= 0
    sd = 10**24
    floor = isqrt(sd*sd*disc)
    cl = (-B+F(floor, sd))/(4*A)
    ch = (-B+F(floor+1, sd))/(4*A)
    if cl == -1:
        assert floor*floor == sd*sd*disc
        return F(1), F(1)
    el = 10**12
    trial = int(el*acos(float(cl))/pi)
    bl = F(trial-20, el)
    bh = F(trial+20, el)
    # Cosine decreases here. The tails after terms 19 and 20 alternate
    # with decreasing magnitude for these arguments.
    assert 0 < bl < bh < 1 and ph*bh < pl
    assert cos_series(ph*bl, 19) > ch and cos_series(pl*bh, 20) < cl
    return bl, bh


def main():
    t = [v*(-1)**i for i, v in enumerate(magseries({1: F(1)}))]
    assert F(2, 5)*t[3]/t[4] == F(153, 155)
    count = testcount = 0
    sigs = set()
    ratio, gaps, hmini = [], [], []
    for w in product([1, 2, 7], repeat=6):
        # A and B are the weights at M=4 and M=2, and C at M=0.
        # Opposite edges have paired indices j and 5-j.
        es = list(zip(combinations(range(4), 2), w))
        A = prod(w)
        B = sum(prod(w0 for (i, j), w0 in es if k not in (i, j)) for k in range(4))
        C = 2*sum(w[j]*w[5-j] for j in range(3))
        Z = 2*A + 2*B + C
        count += 1
        sig = F(2*A, Z), F(2*B, Z)
        if sig in sigs:
            continue
        sigs.add(sig)
        z = magseries({4: sig[0], 2: sig[1], 0: 1-sum(sig)})
        a2 = -z[0]/(3*z[1])
        x2 = a2*a2*z[2]/(t[2]*z[0])
        assert x2 >= 1

        bl, bh = b_bounds(A, B, C)
        xl, xh = bl*bl/a2, bh*bh/a2
        yl, yh = x2*xl**2, x2*xh**2
        assert xl > 0 and xh <= 1 and yl > 0 and yh <= 1
        quadratic = 1-yh-(1-xl)**2
        assert quadratic >= 0, w
        # -log(1-Y) >= 2Y/(2-Y), f increasing on [0,1].
        # At yh=1 use f(0)=0 by continuity.
        fgap = (1-yh)*(2+F(3, 2)*yh/(2-yh)) - (1-xl)
        assert fgap >= 0, (w, float(xl), float(yh), float(fgap))
        if x2 > 1:
            ratio.append((1-yh)/(1-xl)**2)
            gaps.append(fgap)

        d = 10**22
        h = isqrt(x2.numerator*d*d//x2.denominator)
        hi = F(h, d) if F(h, d)**2 == x2 else F(h+1, d)
        assert (hi-F(1, d))**2 < x2 <= hi**2
        q = 1-1/hi
        # f(rho) >= 2 rho and d_2(u) >= 4u imply u_rho <= q/8.
        # The bound on the bonus is increasing in u, and the base
        # x^j(1-7(1-1/x)/17) is increasing in x for x>=1.
        u = q/8
        for j in range(3, L+1):
            H = (-a2)**j*z[j]/(t[j]*z[0])
            upper = hi**j*((1-u)**(-2*j-2)-(2*j+2)*u-F(7, 17)*q)
            assert H >= upper > 0, (w, j, float(H), float(upper))
            testcount += 1
            if x2 > 1:
                hmini.append(H/upper-1)

    assert (count, len(sigs), testcount, len(hmini)) == (729, 66, 924, 910)
    print('labelled, distinct, order-laws, nontrivial, nlast',
          count, len(sigs), testcount, len(hmini), L)
    print('min certified nontrivial relative H excess, edge ratio and f excess',
          float(min(hmini)), float(min(ratio)), float(min(gaps)))
    a = F(11, 30)
    c = F(41, 30)+F(3, 4)*F(13, 16)+a*(F(3, 4)/(9-a)-F(1, 27))
    assert 2-c == F(38167, 6713280)
    print('2 - crude bound =', 2-c, float(2-c))


if __name__ == '__main__':
    main()
