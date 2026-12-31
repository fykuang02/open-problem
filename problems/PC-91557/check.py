from fractions import Fraction as F
from math import factorial


def expi(x, n=50):
    assert 0 <= x < n + 2
    lo = sum(x**i / factorial(i) for i in range(n+1))
    hi = lo + x**(n+1) / factorial(n+1) / (1 - x / (n+2))
    return lo, hi

from math import isqrt


def interval(x):
    t = 10**16
    r = isqrt(x.numerator*t*t//x.denominator)
    return F(r, t), F(r+1, t)


t, r, s, a = map(F, ['.87', '.60', '.33', '.156'])
assert t+s == 2*r and t > r > s > 0
assert 2*a*expi(r)[1]*interval(r/t)[1] < 1
assert 2*a*expi(r)[1]*interval(t/r)[1]*(t/r) < 1
bottom = top = 0
for u, c in [(t, 1), (r, -2*a), (s, a*a)]:
    left, right = interval(u)
    bottom += 2*c/(left if c < 0 else right)
    top += c*expi(u)[int(c > 0)]/(u*(left if c > 0 else right))
assert 0 < top < F('1.333')*bottom
print('Both bond derivative comparisons hold.')
print('Upper bound rounded upward in units of 1e-8:', 1+int(top/bottom*10**8))
