"""Exact checks for the scaled response bound. Run python -B opt.py.

Check the binomial comparison for the root argument by polynomial identity.
At sample x > 1 and n >= 3, certify that even a rational trial scale
with a reduced bonus beats the best uncorrected mixed test over all w > 0.
This checks scalar comparisons only, conditional on the proved estimates.
"""
from fractions import Fraction as F
from math import comb


G = F(7, 17)


def check(cond, context):
    if not cond:
        raise ArithmeticError(context)


def binomial_check():
    # Both sides are polynomials of degree <= 5 in s = m-2.
    # Six values prove the identity, with positive RHS for s >= 0.
    # Since S(6) <= 11/10 this gives B_{2,m}/S(6) - B_{0,m} >= B_{1,m}.
    for s in range(6):
        m = s + 2
        b0, b1, b2 = (comb(m + i, i) for i in (1, 3, 5))
        lhs = 12 * (10*b2 - 11*(b0 + b1))
        rhs = (m + 1) * (s**4 + 22*s**3 + 157*s**2 + 440*s + 268)
        check(lhs == rhs, ("binomial", m, lhs, rhs))


def trial_check(n, x):
    c = (n-G)/2

    def numerator(w):
        return 1-(n+G)/2 + G*w/x + c*w*w

    def slope(w):
        # w^(n+1) times the derivative of numerator(w)/w^n
        return n*(n+G-2)/2 - (n-1)*G*w/x - (n-2)*c*w*w

    for w in (F(0), F(1), x):
        check(slope(w) == w*(G/x+2*c*w)-n*numerator(w), (n, x, w))
    check(slope(1) == G*(n-1)*(1-1/x) > 0, (n, x, "left"))
    check(slope(x) == (n-2)*c*(1-x*x) < 0, (n, x, "right"))
    # The slope is strictly decreasing on w>0. Bracket its unique zero w*.
    lo, hi = F(1), x
    for _ in range(80):
        mid = (lo + hi)/2
        if slope(mid) > 0:
            lo = mid
        else:
            hi = mid
    check(1 < lo < hi <= x and slope(lo) > 0 >= slope(hi), (n, x, "bracket"))

    # At w* the uncorrected bound is (G/x + 2c w*)/(n w*^(n-1)).
    # This expression is decreasing, so its value at lo bounds the maximum.
    old_upper = (G/x + 2*c*lo)/(n*lo**(n-1))
    # At lo the available argument is at least z. For p=(n+1)/3,
    # (1+t)^(p-2) >= 1/(1+z) for 0<=t<=z. Integrating the second
    # derivative in (2) gives the following smaller rational bonus.
    z = lo*lo-1
    bonus = (n+1)*(n-2)*z*z/(36*(1+z))
    improved = (numerator(lo)+bonus)/lo**n
    check(improved > old_upper > numerator(F(1)), (n, x, "strict gain"))


if __name__ == "__main__":
    binomial_check()
    xs = (F(1000001, 1000000), F(201, 200), F(3, 2), F(10), F(40))
    orders = (3, 4, 5, 6, 8, 16, 32, 64)
    for x in xs:
        for n in orders:
            trial_check(n, x)
    print("Binomial identity and", len(xs)*len(orders), "optimized comparisons pass")
