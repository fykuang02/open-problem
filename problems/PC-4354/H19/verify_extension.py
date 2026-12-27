"""Integer and rational checks for README.md. No third-party dependencies.

The analytic H13 grand-energy inequality and trial energies are inputs.
Run with python -I -B -S verify_extension.py.
"""
from fractions import Fraction as F
from math import factorial, isqrt


def check(ok):
    if not ok:
        raise ArithmeticError("H19 extension certificate mismatch")


def atan_partial(x, n):
    return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))


def pi_interval():
    a, b = F(1, 5), F(1, 239)
    t = a
    for _ in range(2):
        check(0 < t < 1)
        t = 2*t/(1-t*t)
    check((t-b)/(1+t*b) == 1)
    lo = 16*atan_partial(a, 10)-4*atan_partial(b, 5)
    hi = 16*atan_partial(a, 11)-4*atan_partial(b, 6)
    pi_lo, pi_hi = F(31415926535, 10**10), F(22, 7)
    check(pi_lo < lo < hi < pi_hi)
    return pi_lo, pi_hi


def disk(lo, hi):
    # s=sqrt(2-sqrt(2)), C=2 sqrt(2+sqrt(2))/pi.
    rt = F(isqrt(2*10**20)+1, 10**10)
    sl, sh, ch = F(76536, 10**5), F(76537, 10**5), F(117633, 10**5)
    check(rt**2 > 2 and sl**2 < 2-rt)
    check(2-sh**2 > 0 and (2-sh**2)**2 < 2)
    check((lo*ch)**2 > 4*(2+rt))
    rad = F(3, 8)
    check(2*hi/17 < rad and 2*(2*hi/24)**2 < rad**2)
    z = rad**2/16
    D = F(121548, 10**5)
    bound = F(1, 8)+(ch*z+2*(ch+sh/8)*z*z)/(D+sl*z)
    check(bound < F(133621, 10**6))
    print("Disk |q| <= 3/8, sqrt(W) <=", bound, "< 0.133621")


def cos_upper(t):
    return sum((-1)**j*t**(2*j)/factorial(2*j) for j in range(9))


def projected(x, lam, beta, pi_lo, pi_hi):
    p = x/2
    n, scale = 256, 10**10
    j, k = p.numerator, p.denominator
    ell, b = int(lam*scale), int(beta*scale)
    check(ell == lam*scale and b == beta*scale)
    c = []
    for i in range(n+1):
        upper = 4*scale*cos_upper(pi_lo*i/n)
        c.append(-(-upper.numerator//upper.denominator))
    total = 0
    for i, u in enumerate(c):
        for r, v in enumerate(c):
            t = -u-v
            a, d = (k-j)*(t-ell), j*(t+8*scale-ell)
            disc = (a-d)**2+4*j*(k-j)*(t+b)**2
            root = isqrt(disc)+1
            f = min(0, 2*(a+d), a+d-root)
            w = (1 if i in (0, n) else 2)*(1 if r in (0, n) else 2)
            total += w*f
    estimate = lam*p+F(total, 8*n*n*k*scale)-(pi_hi/n)**2
    print("e(", x, ") >=", estimate, "weighted sum", total)
    return estimate


def amplitude(x, y, lo, hi):
    d, m = y-F(7, 8), y-x
    z = lo*d/m
    check(0 < z < hi*d/m < 1)
    a = 2*d*sum((-1)**j*z**(2*j)/factorial(2*j+1) for j in range(5))
    check(a < F(2278, 10000))
    print("Contact range", x, "to", y, "a <", F(2278, 10000))


def main():
    lo, hi = pi_interval()
    disk(lo, hi)
    rho = F(7, 8)
    t = F(3, 4)
    slope = F(1041466727786596844, 576460752303423488)
    h13 = -F(813065, 10**6)
    trial = -F(858591473, 10**9)
    check(slope*(rho-t) > h13-trial)
    mu_min = (h13-trial)/(rho-t)
    mu_max = (-F(465, 1000)-h13)/(1-rho)
    check(mu_min == F(364211784, 10**9))
    check(mu_max == F(278452, 10**5) and 4-mu_max == F(121548, 10**5))
    cut1, cut2 = F(988, 1000), F(999, 1000)
    check(2*(cut1-rho) < F(2278, 10000))
    print("y <= 0.988 implies a <= 0.226")
    for cut, y, x, lam, beta in (
        (cut1, cut2, F(46, 100), -F(258, 100), F(424, 100)),
        (cut2, F(1), F(47, 100), -F(247, 100), F(416, 100)),
    ):
        mu = (h13-trial+slope*(cut-rho))/(cut-t)
        check(0 < x < t < rho < cut < y <= 1)
        energy = projected(x, lam, beta, lo, hi)
        rounded = -F(1152, 1000) if x == F(46, 100) else -F(11614, 10000)
        check(energy > rounded and rounded-trial+(t-x)*mu > 0)
        slack = energy-trial+(t-x)*mu
        check(slack > 0)
        print("If y >", cut, "then mu >", mu, "exclusion slack >", slack)
        amplitude(x, y, lo, hi)
    print("PASS all H19 scalar checks")


if __name__ == "__main__":
    main()
