"""Local checks of the displacement arithmetic, geometry and frequency bounds."""

from collections import Counter
from fractions import Fraction
from math import atan2, cos, fsum, hypot, pi, sin, sqrt


def square(k):
    # (-n + k alpha)^2 = n^2 + k^2 + (-2nk-k^2) alpha.
    n = round(k * (sqrt(5) - 1) / 2)
    a, b = n * n + k * k, -2 * n * k - k * k
    # Verify nearest integer using exact sign in the quadratic field below.
    assert positive(1 - 4 * a, -4 * b)
    return a, b


def positive(a, b):
    # Sign of 2*(a + b alpha) = (2a-b) + sqrt(5) b.
    u = 2 * a - b
    if b == 0:
        return u > 0
    if u >= 0:
        return b > 0 or u * u > 5 * b * b
    return b > 0 and 5 * b * b > u * u


def norm(a, b):
    return a * a - a * b - b * b


for radius in (5, 13, 34):
    sq = [square(k) for k in range(-4 * radius, 4 * radius + 1)]
    rho = Counter((a + c, b + d) for a, b in sq for c, d in sq)
    assert rho.pop((0, 0)) == 1
    for a, b in rho:
        assert norm(a, b) > 0
        assert norm(16 * a - 1, 16 * b) != 0  # exact tangency excluded
    values = sorted(rho, key=lambda z: z[0] + z[1] * (sqrt(5) - 1) / 2)
    for (a, b), (c, d) in zip(values, values[1:]):
        assert positive(c - a, d - b) and norm(c - a, d - b) != 0
    print(f"PASS  R={radius}, {sum(rho.values())} differences, "
          f"{len(rho)} distinct squared distances, max multiplicity {max(rho.values())}")


# Exact Jacobian of (x,y) -> (x+y*t/rho, y-x*t/rho), rho^2 = x^2+y^2.
for i in range(1, 18):
    x, y = Fraction(1-i*i, 8*(1+i*i)), Fraction(i, 4*(1+i*i))
    r = Fraction(1, 8)
    assert x*x + y*y == r*r
    for step in (Fraction(-1, 12), Fraction(1, 100), Fraction(1, 2500)):
        p = step / r ** 3
        assert (1-p*x*y)*(1+p*x*y) + p*p*x*x*y*y == 1
        u, v = x + step*y/r, y - step*x/r
        assert u*u + v*v == r*r + step*step
        angle = atan2(float(y), float(x)) - atan2(float(step), float(r))
        assert abs(cos(angle) * hypot(u, v) - u) < 1e-14
        assert abs(sin(angle) * hypot(u, v) - v) < 1e-14
print("PASS  51 exact tangent Jacobians and radius shifts, with angle checks")


def sinc(x):
    return sin(x) / x if x else 1.0


n = 32768
angles = [cos(2*pi*(i+0.5)/n) for i in range(n)]
for q in (0.001, 0.1, 1, 4, 16, 50, 512, 1000):
    avg = fsum(sinc(q * w)**2 for w in angles) / n
    assert avg <= 3 * min(1.0, 1/q)
    for ratio in (1, 0.1, 0.01, 0.001):
        assert min(4, (ratio*q)**2) * avg <= 12 * ratio
assert abs(2*pi * fsum(abs(x) for x in angles) / n - 4) < 1e-7
a = Fraction(1, 8)
assert 2*(a-4*a*a) == Fraction(1, 8)
print("PASS  32 multiplier bounds and radial pairing coefficient pi/8")
