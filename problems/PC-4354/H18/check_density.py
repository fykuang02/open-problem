"""Exact bounds for the free square-lattice density at two chemical potentials.

Standard library only. All endpoint and series computations use rational numbers.
"""
from fractions import Fraction as Q
from math import comb

S_LO = Q("0.118279790396268330275")
S_HI = Q("0.118279790396268330276")
PI_LO = Q("3.141592653589793238462643383279")
PI_HI = PI_LO + Q(1, 10**30)


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


def atan(x, n):
    return sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(n+1))


def check_pi():
    x, y = Q(1, 5), Q(1, 239)
    t = x
    for _ in range(2):
        check(0 < t < 1, "angle before doubling")
        t = 2*t/(1-t*t)
    check(t > y and (t-y)/(1+t*y) == 1, "Machin identity")
    check(PI_LO < 16*atan(x, 23)-4*atan(y, 8), "lower pi")
    check(16*atan(x, 22)-4*atan(y, 9) < PI_HI, "upper pi")


def log_interval(x):
    # log x = 2 atanh((x-1)/(x+1)), with a geometric tail.
    t = (x-1)/(x+1)
    n = 36
    check(0 < t < 1, "log series argument")
    low = 2*sum(t**(2*k+1)/(2*k+1) for k in range(n))
    return low, low+2*t**(2*n+1)/((2*n+1)*(1-t*t))


def deficit(s):
    """An enclosure of 1 - n_free(-2s), including both spin components."""
    check(0 < s < Q(1, 8), "s range")
    a, b = log_interval(Q(2))
    c, d = log_interval(1/(8*s))
    left, right = 6*a+c, 6*b+d
    check(2 < left <= right, "positive summands")
    z = (s/2)**2
    n = 12
    lower = upper = Q(0)
    for k in range(n):
        coef = Q(comb(2*k, k), 4**k)**2
        shift = 2*sum(Q(1, j) for j in range(k+1, 2*k+1))
        check(0 < coef <= 1 and 0 <= shift < 2, "series data")
        factor = coef*z**k/(2*k+1)
        lower += factor*(left+Q(1, 2*k+1)-shift)
        upper += factor*(right+Q(1, 2*k+1)-shift)
    upper += (right+1)*z**n/(1-z)
    return 2*s*lower/PI_HI**2, 2*s*upper/PI_LO**2


def main():
    check_pi()
    print("PASS Machin enclosure of pi with width 10^-30")
    check(S_HI - S_LO == Q(1, 10**21), "width")
    for s, sign in [(S_LO, -1), (S_HI, 1)]:
        low, high = deficit(s)
        scale = 10**25
        lo = ((low-Q(1, 8))*scale)//1
        hi = -(((Q(1, 8)-high)*scale)//1)
        check(lo <= hi and sign*lo > 0 and sign*hi > 0, "density sign")
        print(f"s = {s}, 10^25*(7/8 - n_free(-2s)) in [{lo}, {hi}]")
    print("PASS 0.118279790396268330275 < -mu_free/2 < 0.118279790396268330276")


if __name__ == "__main__":
    main()
