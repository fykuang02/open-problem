"""Independent checks of the shape separation and the two different moment comparisons."""
from fractions import Fraction as Q
from math import factorial


def exp_minus(x, n):
    return sum((-x) ** i / factorial(i) for i in range(n + 1))


# Alternating series bounds at x <= 1 for the two-wave-number test.
one_hi = exp_minus(Q(1), 12)
quarter_lo = exp_minus(Q(1, 4), 13) / 4
tol = Q(1, 100)
hydro_ratio_lb = (quarter_lo - tol) / (one_hi + tol)
critical_ratio_ub = Q(11, 36)
assert hydro_ratio_lb > critical_ratio_ub
print("diffusive ratio lower bound =", hydro_ratio_lb)
print("quadratic response ratio upper bound =", critical_ratio_ub)

# For a critical moment of order m the relevant small-s exponent is m/z-b.
for d in (1, 2, 3):
    z = Q(3, 2)
    b = 1 + d/z
    m = d + z
    assert m / z == b
    assert (m - Q(1, 2)) / z < b < (m + Q(1, 2)) / z
    print(f"d={d}, z={z}, b={b}, onset-only exponent balance at m={m}")

# A family of exact rescaled Gaussian derivatives has width w=s^(-1/z).
# The following factors multiply the positive, s-independent moment integrals.
for a in (2, 3, 4):
    factors = []
    for j in (1, 2, 3, 4):
        s, w = Q(1, 8**j), Q(4**j)
        # d=1, z=3/2, s^(1+d/z) = 2^(-5j)
        assert s**2 * w**3 == 1
        factors.append(w**a / 2**(5*j))
    print(f"moment {a} scale factors:", " ".join(map(str, factors)))
    assert (factors[-1] < factors[0]) == (a < Q(5, 2))

# At thermal time any positive m suffices. Normalize 2M/(m_d c_*) to 4.
# Take U as a power of 2 and bound 4/U^m strictly below one exactly.
for m in [Q(1,8), Q(1,2), Q(1), Q(5,2), Q(3)]:
    power=1+2//m
    assert power*m>2
    assert Q(4)**m.denominator < (2**power)**m.numerator
    print(f"thermal Chebyshev test m={m}, U=2^{power}, normalized tail < 1")

for U in (Q(1), Q(2), Q(5)):
    for D0 in (1, U*U, 4*U*U):
        A=Q(7,5)
        assert min(Q(1),A/(4*U*U)) <= A/D0
print("amplitude substitution on the thermal comparison branch passed")
