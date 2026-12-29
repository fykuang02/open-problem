"""Independent half-line check for TEN.md, with a different subdivision."""
from fractions import Fraction as F
from functools import lru_cache
from audit_overlap import lower_root, upper_root
from check_energy import check

H, beta = F(1911, 1000), F(183, 1000)
edges = (F(0), F(11, 16), F(59, 64), F(1))
caps = (F(7, 10), F(7, 8), F(7, 10))


@lru_cache(None)
def marginal(a, b, cap):
    # sigma^2=1-7u^2 to the left of cap/2 and increasing to its right.
    mid = max(a, min(F(1, 2), b))
    u = lower_root(a/(1-a))
    if b <= cap*cap/(4+cap*cap):
        v = 1-7*b/(1-b)
    elif a >= cap*cap/(4+cap*cap):
        v = 1-cap*cap-max(F(0), 2*cap-u)**2/3
    else:
        v = 1-7*cap*cap/4
    check(v >= 0, "sigma^2")
    return mid*(1-mid), min(cap, 2*u), lower_root(v)


def accept(a, b, c, d, first, second):
    va, ra, sa = marginal(a, b, first)
    vb, rb, sb = marginal(c, d, second)
    # For fixed x, enlarge q and t in the radical and decrease the RHS.
    t = upper_root(va*vb)
    q = max(p+r-2*p*r for p in (a, b) for r in (c, d))
    z = 1+H*(ra*rb+sa*sb/2)
    m = max(a*c, (1-b)*(1-d))
    # Prove the equivalent squared inequality on [m,infinity).
    A = z*m+beta-t
    C = A*A-m*m-q*m-t*t
    L = 2*z*A-2*m-q
    Q = z*z-1
    return A > 0 and C >= 0 and Q > 0 and (L >= 0 or L*L <= 4*Q*C)


def main():
    n = depth = 0
    area = F(0)
    # Products of three closed intervals, split on the longer side.
    for i, x in enumerate(caps):
        for j, y in enumerate(caps):
            stack = [(edges[i], edges[i+1], edges[j], edges[j+1], 0)]
            while stack:
                a, b, c, d, level = stack.pop()
                if accept(a, b, c, d, x, y):
                    area += (b-a)*(d-c)
                    depth = max(depth, level)
                    n += 1
                else:
                    check(level < 64, "depth")
                    if b-a >= d-c:
                        mid = (a+b)/2
                        stack.extend([(a, mid, c, d, level+1), (mid, b, c, d, level+1)])
                    else:
                        mid = (c+d)/2
                        stack.extend([(a, b, c, mid, level+1), (a, b, mid, d, level+1)])
    check(area == 1, "cover")
    print("ten factors, intervals", n, "max binary depth", depth)


if __name__ == "__main__":
    main()
