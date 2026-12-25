"""Certify two-site upper bounds by rational endpoint comparisons, Python 3."""
from fractions import Fraction as F
from math import isqrt


def upper_expression(q, s, delta):
    # All three terms in this sum decrease with q.
    cost_inverse = (1 / (2*q**3) + 1 / (q**2*(2*q**3+s**2*q**2))
                    + delta**2 / (2*q**3*s**2))
    return cost_inverse


def fraction(q_num, q_cost, s, delta):
    x = s**2*q_num * upper_expression(q_cost, s, delta)
    return x / (1 + x)


def main():
    scale = 10**28
    r = isqrt(5*scale**2)
    qlo = F(r-scale, 2*scale)
    qhi = F(r+1-scale, 2*scale)
    delta = F(1, 2)
    for s, left, right in [(F(1, 4), '0.380017791944', '0.380017791945'),
                           (F(1, 2), '0.577549055300', '0.577549055301')]:
        lo = fraction(qlo, qhi, s, delta)
        hi = fraction(qhi, qlo, s, delta)
        if not F(left) < lo <= hi < F(right):
            raise ArithmeticError('interval check failed')
        print(f'R=1 delta={delta} s={s}   {left} < two-site upper bound < {right}')


if __name__ == '__main__':
    main()
