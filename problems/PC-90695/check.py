"""Rational upper sums for PC-90695. Only the display uses floating point."""
from fractions import Fraction as F
from math import factorial


if not __debug__:
    raise RuntimeError("Enable assertions for this certificate.")


def sine(x, j):
    return sum((-1)**k * x**(2*k+1) / factorial(2*k+1) for k in range(j+1))


def cosine(x, j):
    return sum((-1)**k * x**(2*k) / factorial(2*k) for k in range(j+1))


def exp_lower(x):
    assert x >= 0
    total = term = F(1)
    for i in range(1, 25):
        term = term*x/i
        total += term
    return total


a, H, A, b = F(23, 20), F(23, 2), F(169, 100), F(5, 4)
pl, pu = F(157, 50), F(1257, 400)
# 3 < pi < 4. The signs of sin at the two endpoints imply pl < pi < pu.
assert sine(pl, 9) > 0 > sine(pu, 10)
assert cosine(a, 4)*2 < sine(a, 5)
assert cosine(a, 5) > 0
assert 2*(sine(a, 4)/cosine(a, 5)+cosine(a, 4))/pl < A
z = 4*sum(F((-2)**k, factorial(k)*(2*k+1)) for k in range(6))
assert z > 0 and 4*z*z > 18
assert b**3 < F(7, 5)**2


def majorant(x):
    excess = max(F(0), x-pl/2)
    return (1+excess)/2*A*(x-a)*min(x, pu/2)+(A+1)*excess


def upper_units(y, gap):
    # Each gap satisfies b*gap > 3/2, so beta^(3/2)*exp(-beta*gap)
    # is decreasing on [b, infinity). Round b*gap down and cost up.
    assert b*gap > F(3, 2)
    arg = F((10000*b*gap).__floor__(), 10000)
    bound = majorant(y)/exp_lower(arg)
    assert isinstance(bound, F)
    return -(-scale*bound).__floor__()


scale = 10**10
acc_q = acc_r = 0
for k in range(460, 1257):
    x, y = F(k, 400), F(k+1, 400)
    # Use x <= u <= min(y, pi). The last cost still uses the full width.
    cx = cosine(x, 8)
    q_lo = H*(cosine(F(1, 2), 5)-cx)-12*sine((y-F(1, 2))/2, 6)
    r_lo = (H-6)*(1-cx)
    acc_q += upper_units(y, q_lo)
    acc_r += upper_units(y, r_lo)

# Equation (2) contributes 2, two draws contribute 2, one side contributes 2.
prefactor = 2*2*2*F(7, 5)
q_cost = prefactor*F(acc_q, 400*scale)
r_cost = prefactor*F(acc_r, 400*scale)
c = A/H + q_cost + r_cost
assert all(isinstance(x,F) for x in (q_cost,r_cost,c))
print("intervals", 1257-460)
for name, value in [("5A/H", 5*A/H), ("5c_Q", 5*q_cost), ("5c_R", 5*r_cost),
                    ("5c", 5*c)]:
    print(name, "upper bound", value, "rounded", round(float(value), 10))
assert 5*c < F(988, 1000)
