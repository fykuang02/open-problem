"""Independent check of the scalar pair inequality in OVERLAP.md.

For p,r in [0,1] put t(p)=sqrt(p(1-p)), w=t(p)t(r),
q=p(1-r)+r(1-p), M=max(pr,(1-p)(1-r)) and
rho(p)=min(13/20,sqrt(p/(1-p))) with rho(1)=13/20.
Let K=rho(p)rho(r)+sqrt((1-rho(p)^2)(1-rho(r)^2))/2.
This script directly certifies, for every x >= M,

    sqrt(x^2 + q*x + w^2) + w <= (1 + H*K)*x + B.

All operations use exact fractions except for directed bounds on square
roots. The check does not use the endpoint simplification in check_overlap.
"""

from collections import Counter
from fractions import Fraction as F
from math import isqrt

S = 2**30
H = F(1911, 1000)
B = F(2068, 10000)
CAP = F(13, 20)


def lower_root(x):
    return F(isqrt(S*S*x.numerator // x.denominator), S)


def upper_root(x):
    return lower_root(x) + F(1, S)


def marginal(a, b):
    # Extremum of p(1-p) at the point nearest 1/2.
    p = max(a, min(F(1, 2), b))
    lo = CAP if a == 1 else min(CAP, lower_root(a/(1-a)))
    hi = CAP if b == 1 else min(CAP, upper_root(b/(1-b)))
    return p*(1-p), lo, 1-hi*hi


def good(a, b, c, d):
    # Bound the two sides separately at fixed x, over [a,b] x [c,d].
    tp2, lp, cp = marginal(a, b)
    tr2, lr, cr = marginal(c, d)
    w = upper_root(tp2*tr2)
    q = max(p+r-2*p*r for p in (a, b) for r in (c, d))
    z = 1 + H*(lp*lr + lower_root(cp*cr)/2)
    m = max(a*c, (1-b)*(1-d))
    # Write x=m+y. Check z*x+B-w positive and the squared difference
    # C + L*y + Q*y^2 nonnegative on the entire half-line y >= 0.
    A = z*m + B - w
    C = A*A - (m*m + q*m + w*w)
    L = 2*z*A - (2*m + q)
    Q = z*z - 1
    return A > 0 and C >= 0 and Q > 0 and (L >= 0 or L*L <= 4*Q*C)


def main():
    counts = Counter()

    def cover(p, r, depth):
        side = F(1, 2**depth)
        if good(p, p+side, r, r+side):
            counts[depth] += 1
            return
        if depth >= 30:
            raise ArithmeticError((p, r, side))
        for a in (p, p+side/2):
            for c in (r, r+side/2):
                cover(a, c, depth+1)

    cover(F(0), F(0), 0)
    if sum(F(n, 4**d) for d, n in counts.items()) != 1:
        raise ArithmeticError("area")
    print("direct pair inequality, leaves", sum(counts.values()),
          "max depth", max(counts))


if __name__ == "__main__":
    main()
