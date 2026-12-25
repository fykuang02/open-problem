"""Numerical consistency checks for the unit-hopping, tracial Hubbard formulas.

Run with Python 3, NumPy and SciPy using python check_integrals.py.
All quadratures and truncations are deterministic. These tests check signs,
prefactors and integral identities. They do not establish scaling limits.
"""

from math import comb, pi
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import jv

CHI = 1.0 / 8.0


def check(value, expected, tol=2e-11):
    error = np.max(np.abs(np.asarray(value) - expected))
    if not error <= tol * (1 + np.max(np.abs(expected))):
        raise ArithmeticError((value, expected, error))
    return float(error)


def rule(n):
    nodes, weights = leggauss(n)
    return (nodes + 1) / 2, weights / 2


def velocities():
    # Momentum orientation matters before taking a symmetric velocity average.
    k = 2 * pi * (np.arange(151) + 0.273) / 151
    v = 2 * np.sin(k)
    e = lambda x: -2 * np.cos(x)
    j = lambda x: np.sin(x)
    errors = []
    t, a = 7.5, 0.87
    for p in [1.75, -2.27, 1.68 + 0.55j]:
        q = p / t
        g = 1j * t * (e(k + q / 2) - e(k - q / 2))
        current = j(k + q / 2) + j(k - q / 2)
        errors.append(check(g, 2j * t * np.tan(q / 2) * current))
        errors.append(check(current, v * np.cos(q / 2)))
        errors.append(check(np.mean(np.exp(a * g)), jv(0, 4 * a * t * np.sin(q / 2))))
        # The asymmetric test detects reversal of the free velocity.
        errors.append(check(np.mean(v * np.exp(a * g)), 2j * jv(1, 4 * a * t * np.sin(q / 2))))
    for n in range(1, 7):
        errors.append(check(np.mean(v ** (2 * n)) / comb(2 * n, n), 1.0))

    # Compare the two Fourier momenta with the position shift of (V11).
    p, r, w = -1.7, 0.13, -0.78
    u, weight = rule(96)
    h = 16 * u - 8
    amp = 16 * weight * np.exp(-0.5 * h**2) / np.sqrt(2 * pi)
    pair = np.sum(amp * np.exp(1j * (r * h + a * ((p - h) * v[:, None] + h * w))), axis=1)
    errors.append(check(pair, np.exp(1j * a * p * v - 0.5 * (r + a * (w - v))**2)))
    print(f"V1, V3, V4, V11 and free P1    maximum error {max(errors):.3e}")


def contact():
    # Choose |a(v-w)| < 1 and interior points. The cutoff is identically
    # one on every test segment. Integrate the regular part in (P9) directly.
    u, weight = rule(48)
    p = -1.39
    root = np.sqrt(CHI)
    errors = []
    for v, w in [(0.65, -0.37), (-0.46, 0.42)]:
        d = v - w
        F = lambda b, z: np.exp(1j * p * b * z)
        c = lambda r: -1j * root * np.sign(r) * np.exp(1j * p * r)
        bfun = lambda a, r: c(r) * (F(a, v) - F(a, w)) / d

        def residual(a, r):
            time = c(r) * 1j * p * (v * F(a, v) - w * F(a, w)) / d
            return time - 1j * p * v * bfun(a, r) + d * 1j * p * bfun(a, r)

        def jump(a, r):
            s = r / d
            val = -2j * root * np.sign(a * d) * F(s, v) * (F(a - s, v) - F(a - s, w)) / d
            return np.where((s / a > 0) & (s / a < 1), val, 0.0)

        for a in (0.61, -0.61):
            for f in (-0.25, 0.32, 0.82, 1.28):
                r = d * a * f
                points = [0, a * (1 - f), a] if 0 < f < 1 else [0, a]
                val = bfun(a, r)
                for lo, hi in zip(points, points[1:]):
                    b = lo + (hi - lo) * u
                    val -= (hi - lo) * np.sum(weight * F(a - b, v) * residual(b, r - d * (a - b)))
                errors.append(check(val, jump(a, r)))

        # Pair the negative-time response against the positive-time residual,
        # using the full interior of its triangular support, before integration
        # by parts. Compare with the fixed-velocity integrand of (P1).
        a = 0.61
        b = a * u[:, None]
        r = (b - a) * d * u
        lhs = -a * np.sum(weight[:, None] * weight * np.abs(d * (b - a))
                          * np.conj(jump(b - a, r)) * residual(b, r))
        delta = lambda y: F(y, v) - F(y, w)
        rhs = -2 * CHI * a * np.sum(weight * delta(a * u) * delta(a * (1 - u))) / abs(d)
        errors.append(check(lhs, rhs))
    print(f"P6, P9, P10 and P1 contact    maximum error {max(errors):.3e}")


def angular_pair():
    # Draw v,w as 2 cos(theta), 2 cos(phi) with independent uniform angles.
    # Fold the square at theta=phi to avoid the absolute-value cusp.
    u, weight = rule(52)
    theta = pi * u[:, None]
    phi = theta * u
    v, w = 2 * np.cos(theta), 2 * np.cos(phi)
    prob = 2 * u[:, None] * weight[:, None] * weight
    check(np.sum(prob), 1)
    check(np.sum(prob * (w - v)), 16 / pi**2)
    s, ds = rule(36)

    print("P1 velocity and time integral vs A1 front formula")
    for a, p in [(1, 0.39), (1, 2.17), (1.24, -4.37), (0.83, 1.71 + 0.43j)]:
        delta = lambda b: np.exp(1j * p * b * v) - np.exp(1j * p * b * w)
        val = -2 * CHI * a * sum(db * np.sum(prob * delta(a * b) * delta(a * (1 - b)) / (w - v))
                                 for b, db in zip(s, ds))
        z = 2 * a * p
        ref = a * (np.sin(z) / z - np.cos(z)) / (2 * pi**2)
        error = check(val, ref)
        print(f"  a={a:4.2f} p={str(p):>12}  integral {val.real: .10f}{val.imag:+.10f}i  error {error:.3e}")

    print("P2 positive even-moment loss vs A2 signed front measure")
    for n in range(2, 13, 2):
        avg = sum(db * (b * v + (1 - b) * w)**n for b, db in zip(s, ds))
        val = 4 * CHI * np.sum(prob * ((v**n + w**n) / 2 - avg) / (w - v))
        ref = (2**n - 2**n / (n + 1)) / (2 * pi**2)
        error = check(val, ref)
        print(f"  n={n:2d}  loss {val: .10f}  error {error:.3e}")


def bessel(t):
    # Include a margin beyond the turning point and check normalization and
    # the exact second moment as diagnostics of the finite truncation.
    z = 2 * t
    x = np.arange(int(np.ceil(z + 24 * (1 + z)**(1 / 3) + 50)) + 1)
    mass = jv(x, z)**2
    check(2 * np.sum(mass) - mass[0], 1)
    check(np.sum(x**2 * mass) / t**2, 1)
    return x, mass


def transfer():
    # For a spinless gas at density 1/2 the variance of the change of left
    # number is Tr((P_x(t)-P_0)^2)/4. Verify it for several displaced cuts
    # using independent one-particle eigenmodes of a long open chain.
    L = 128
    index = np.arange(1, L + 1)
    k = pi * index / (L + 1)
    modes = np.sqrt(2 / (L + 1)) * np.sin(np.outer(index, k))
    p0 = np.diag((index <= L // 2).astype(float))
    errors = []
    for t in (0.72, 3.5, 8.25):
        prop = (modes * np.exp(2j * t * np.cos(k))) @ modes.T
        x, mass = bessel(t)
        for cut in (-5, 0, 3, 8):
            left = prop[:L // 2 + cut]
            var = np.sum(np.abs(left.conj().T @ left - p0)**2) / 4
            ref = (np.sum((np.abs(x - cut) + np.abs(x + cut)) * mass) - abs(cut) * mass[0]) / 4
            errors.append(check(var, ref))
    print(f"Open chain displaced-cut variance vs Bessel sum    maximum error {max(errors):.3e}")
    print("Free variances per unit time and the no-passing tracer scale")
    print("       t     one species   spin or eta (T5)   count / rho^2")
    rho = 0.5
    for t in (1, 4, 16, 64, 256, 1024):
        x, mass = bessel(t)
        one = np.sum(x * mass) / (2 * t)
        spin = one / 2
        proxy = one / rho**2
        print(f"  {t:6d}     {one: .10f}     {spin: .10f}      {proxy: .10f}")
    print(f"  limits     {1/pi: .10f}     {1/(2*pi): .10f}      {4/pi: .10f}")
    check(one, 1 / pi, 1e-6)
    print("The last column rescales the free count variance at rho=1/2.")
    print("It tests the predicted tracer variance rate, twice the heat coefficient.")
    print("It is not a finite-time equality with a tagged particle variance.")


if __name__ == "__main__":
    velocities()
    contact()
    angular_pair()
    transfer()
    print("All numerical checks passed.")
