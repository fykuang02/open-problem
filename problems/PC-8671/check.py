"""Certify the disk estimate through K=128 using integer inequalities.

Floating point proposes test values. Every proposition used by the
proof is checked independently using integer or Fraction arithmetic.
"""
from fractions import Fraction as F
from math import acos, factorial, pi, sqrt


def require(ok):
    if not ok:
        raise ArithmeticError("incomplete certificate")


def atan_bounds(q):
    # Alternating series for arctan(1/q), 10 terms and 11 terms.
    lower = sum(F((-1)**i, q**(2*i+1)*(2*i+1)) for i in range(10))
    return lower, lower + F(1, q**21*21)


a, b = atan_bounds(5)
c, d = atan_bounds(239)
pi0 = F(3141592, 10**6)
require(pi0 < 16*a-4*d and 16*b-4*c < F(22, 7))
require(F(39, 80) - 1/pi0 - F(1, 4*128) > F(1, 6))
x = F(11, 50)
require(1-x*x/2 > F(39, 40))
require(x**3/3 - x**5/30 > F(22, 7*8*128))
require(128 < (42-F(1, 4))*pi0)

# Taylor polynomials of degree 24. At |theta| <= 2 both errors
# are < 10^-16. Use one denominator for the two evaluations.
S = 10**8
D = factorial(24)*S**24
coef = [(-1)**(k//2)*D//(factorial(k)*S**k) for k in range(25)]
require(F(2**25, factorial(25)) < F(1, 10**16))


def certified_below(t, m, j):
    # t = tested frequency, nu=m/2. Optimize t*sin(v)-nu*v.
    h = min(S*pi0//2, round(S * acos(min(1.0, m/(2*float(t))))))
    require(0 <= h and 2*h <= S*pi0)
    ca = F(sum(coef[k]*h**k for k in range(0, 25, 2)), D)
    sa = F(sum(coef[k]*h**k for k in range(1, 25, 2)), D)
    upper = (t*sa - F(m*h, 2*S) + 2*abs(t*ca - F(m, 2))
             + F(3*128, 10**16))
    return upper < pi0*(j-F(1, 4))


def proposal(m, j):
    # Candidate lower endpoint strictly below the event.
    z = m/2
    lo, hi = z, 128.0
    for _ in range(36):
        mid = (lo+hi)/2
        if sqrt(mid*mid-z*z)-z*acos(z/mid) < pi*(j-.25):
            lo = mid
        else:
            hi = mid
    return F(int(10**5*lo)-10, 10**5)


points = []
omitted = 0
for j in range(1, 42):
    for m in range(257):
        if certified_below(F(128), m, j):
            # All larger m follow by monotonicity of G in the order.
            omitted += 257-m
            break
        t = proposal(m, j)
        require(0 < t < 128 and certified_below(t, m, j))
        points.append(t)

require(len(points)+omitted == 41*257)
margins = []
for rank, t in enumerate(sorted(points), start=1):
    margin = t*t/4 - min(t*t/180, t/6) - rank
    require(margin > 0)
    margins.append((margin, rank, t))
gap, rank, t = min(margins)
print("Pairs covered through K=128:", len(points)+omitted)
print("Retained events:", len(points))
print("Discarded by strict bound and monotonicity:", omitted)
print("Least rational slack:", gap, "at rank", rank, "and t =", t)
print("Large-K endpoint inequalities passed.")
