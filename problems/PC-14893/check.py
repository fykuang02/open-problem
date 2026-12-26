"""Rational lower certificate for the BCC Hessian in the two cubic sectors."""
from fractions import Fraction as F
from itertools import product
from math import factorial


def atan_bounds(q):
    # 1/q is between zero and one
    partial = sum((-1)**k * F(1, (2*k+1)*q**(2*k+1)) for k in range(8))
    return partial, partial + F(1, 17*q**17)


a, b = atan_bounds(5)
c, d = atan_bounds(239)
pi_lo, pi_hi = 16*a-4*d, 16*b-4*c
assert F('3.14159') < pi_lo < pi_hi < F('3.14160')


def exp_partial(x, k):
    return sum((-x)**i / factorial(i) for i in range(k+1))


totals = [F(0), F(0)]
for direct in (True, False):
    lo, hi, zlo, zhi = map(F, ('1.246', '1.247', '.287', '.288') if direct
                           else ('1.979', '1.980', '.138', '.139'))
    power = 16 if direct else 4
    assert lo**3 < pi_lo**3/power < pi_hi**3/power < hi**3
    assert zlo < exp_partial(hi, 15) < exp_partial(lo, 16) < zhi
    coeff = [F(0), F(0)]
    for x, y, z in product(range(-4, 5), repeat=3):
        if direct and not x % 2 == y % 2 == z % 2:
            continue
        if not direct and (x+y+z) % 2:
            continue
        n = x*x+y*y+z*z
        if n == 0 or n > 16:
            continue
        plus = lo + (F(3, 2*n) if direct else F(2, n)+2/(hi*n*n))
        minus = 1 + (F(1, 2) if direct else F(1))/(lo*n)
        for i, p in enumerate((x*x-y*y, 2*x*y)):
            coeff[i] += (zlo**n*p*p*plus - zhi**n*(x*x+y*y)*minus)/n
    for i in range(2):
        totals[i] += coeff[i]
    print('direct' if direct else 'dual', 'lower bounds times 10^6, floored:',
          *(int(10**6*v//1) for v in coeff))

ratio = F(3, 10)*F(18, 17)**2
tail = 108*17**2*F(3, 10)**17/(1-ratio)
assert tail < F(1, 10000)
assert totals[0]-tail > F(6, 100)
assert totals[1]-tail > F(55, 100)
print('discarded negative tail below 1/10000')
print('Hessian / 4 exceeds 0.06 and 0.55 respectively')
for n in range(2, 101):
    # Exact arithmetic for 3 n^2 < 3 (N/2)^(2/3) < 3 n^2 + 1/8.
    for k in range(1, n//9 + 1):
        N = 2*n**3 + k
        assert (3*n*n)**3 < 27*F(N, 2)**2 < (3*n*n+F(1, 8))**3
print('sample trace thresholds: OK')
