"""Finite consistency checks. No persistence exponent is evaluated."""

from fractions import Fraction
from math import cos, cosh, exp, expm1, fsum, log, sin, sqrt


def simpson(g, end, n):
    assert n % 2 == 0
    h = end / n
    return h / 3 * fsum((1 if i in (0, n) else 2 if i % 2 == 0 else 4)
                        * g(i * h) for i in range(n + 1))


def kernel(u, t):
    return exp(-t * t / 16 if u == 0 else -log(cosh(sqrt(u) * t / 2)) / (2 * u))


def spectrum(u, w):
    def f(v):
        s = u * v
        a = -s / expm1(-s) if s else 1.0
        y = sqrt(u) * v * w / 2
        return exp(-v / 4) * a * ((sin(y) / y) ** 2 if y else 1.0)

    return exp(-w * w * simpson(f, 192, 12000))


count = 0
for u in (0.0, 0.0001, 0.01, 0.1, 0.5):
    mass = simpson(lambda t: kernel(u, t), 192, 12000)
    for w in (0.15, 0.45, 0.9, 1.4):
        q = simpson(lambda t: kernel(u, t) * cos(t * w), 192, 12000) / mass
        assert abs(q - spectrum(u, w)) < 1e-8
        count += 1
print(f"PASS  {count} normalized covariance transforms vs spectral integral (abs < 1e-8)")


# Full-period one-harmonic cone with coefficient variances 1, exp(t), exp(t).
# Given survival, cos(polar angle) is uniform on [c,1] in standardized space.
for t in (-3, -1, 0, 0.6, 3):
    c = sqrt(exp(t) / (1 + exp(t)))
    e2 = (1 + c + c ** 2) / 3
    e4 = sum(c ** k for k in range(5)) / 5
    mean = 3 * (1 - e2)
    var = 15 * (1 - 2 * e2 + e4) - mean ** 2
    first = 0.5 * (mean - 2)
    second = -0.5 * mean + 0.25 * var
    # P = (1-c)/2 and dc/dt = c(1-c^2)/2.
    assert abs(first + c * (1 + c) / 2) < 1e-12
    assert abs(second + (1 + 2 * c) * c * (1 - c * c) / 4) < 1e-12
    assert 0.25 * var <= mean + 1e-12
print("PASS  5 circular cones, analytic score, curvature and conditional variance bound")


for k in range(11):
    power = Fraction(1, 2) - k
    assert power * (power - 1) == -Fraction(1, 4) + k + k * (k - 1)
b = Fraction(2, 9)
assert 9 * b == 2 and 2 * b == Fraction(4, 9)
print("PASS  11 monomials in the time change and exact bandwidth exponents")


def moving(v, x):
    if v == 0:
        return exp(-x * x / 8)
    return exp(-(expm1(v * x) - v * x) / (4 * v * v))


for v in (-0.5, -0.25, -0.01, 0.0, 0.01, 0.25, 0.5):
    def overlap(lag):
        return simpson(lambda t: moving(v, t-64) * moving(v, t-64+lag), 128, 16000)

    normalizer = overlap(0)
    for lag in (0.01, 0.3, 1.5, 4.0, 7.0):
        assert abs(overlap(lag) / normalizer - kernel(v * v, lag)) < 1e-9
print("PASS  35 centered moving-average covariances across both signs and zero (abs < 1e-9)")
