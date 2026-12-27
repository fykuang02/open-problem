"""Independent diagnostics for the quantitative estimates in PC-91023."""
from fractions import Fraction as Q
from math import acos, cos, exp, log, pi, sin, sqrt

import numpy as np
from scipy.integrate import cumulative_trapezoid, quad, solve_ivp
from scipy.special import i0e


def exponents():
    p = Q(1, 2)/Q(5, 2)
    loss = (-p/(1-p), 1/(1-p))
    smooth = -1+Q(1, 2)*Q(5, 4)
    strip = (-Q(1, 4), 1)
    oversized = (-Q(1, 2)+Q(1, 8), Q(3, 2))
    assert loss == (-Q(1, 4), Q(5, 4))
    assert max((smooth, 1), strip, oversized, (-Q(1, 3), 1)) < loss
    assert Q(8)*Q(3, 8) == 3
    print("Exponent ledger passed, lower (power, log power)", *map(str, loss))


def clip_tests():
    print("Symmetric difference, clipping loss / difference^(5/2)")
    for delta in (0.0001, 0.1, 1, 2, 4):
        v = 2*integral(lambda r: (r*(2-delta*r))**1.5, 0, 0.25)
        assert v >= 1/40
        print(f"{delta:.4f}  {v:.9f}")
    assert abs(integral(lambda x: (9-x*x), -3, 3)-36) < 1e-12
    assert 3**4 < 162


def pointwise_tests():
    print("R, z, scaled absolute nonlinear error at 4096 and 8192 cells")
    for R in (128, 512, 2048):
        d = 8*log(R)/R
        for z in (8, 32, 128, 512):
            scaled = []
            for n in (4096, 8192):
                s = (np.arange(n)+0.5)/n
                u = 2*R*np.minimum(s, 1-s)
                q = sqrt(2*R/pi)*np.exp(-d*u)*i0e((1-d)*u/2)*(u < 3*R/8)
                # Exact transfer of midpoint cells, compared with their exact
                # linear term. No computation at complex frequencies here.
                g = np.sqrt((q*q-z*z).astype(complex))
                a, b = np.cosh(g/n), np.sinh(g/n)/g
                x, y = 1+0j, 0j
                for t, m, v in zip(a+1j*z*b, -q*b, a-1j*z*b):
                    x, y = t*x+m*y, m*x+v*y
                assert abs(abs(x)**2-abs(y)**2-1) < 2e-9
                linear = np.sinc(z/(n*pi))*np.mean(q*np.exp(1j*z*(2*s-1)))
                assert abs(y.imag)+abs(linear.imag) < 1e-9
                scaled.append(abs(-y-linear)*(1+z)**1.5/log(2+z))
            assert abs(scaled[0]-scaled[1]) < 0.025
            assert max(scaled) < 1.0  # diagnostic for these samples only
            print(R, z, *(f"{v:.8f}" for v in scaled))


def integral(f, a, b):
    v, err = quad(f, a, b, epsrel=3e-11, epsabs=2e-12, limit=250)
    assert err < 2e-8*(1+abs(v))
    return v


def exit_tests():
    print("Cauchy overshoot strip: distance, probability")
    for b in (0.5, 0.02, 1e-4, 1e-8):
        # Start at 1-b, integrate the exit density from 1+b to 1+2b.
        prob = integral(lambda t: sqrt((2-b)/(2+b*t))/(pi*(1+t)*sqrt(t)), 1, 2)
        assert prob > 1/(6*pi)
        print(f"{b:.1e}  {prob:.9f}")
    entropy = integral(
        lambda t: log(2*cos(t)**2/(pi*sin(t)))/pi, 0, pi/2
    )
    assert abs(entropy+log(pi)/2) < 1e-9
    print(f"weighted log constant {entropy:.10f}")
    print("cap: epsilon, majorant log excess / (epsilon log(1/epsilon))")
    for h in (1e-2, 1e-4, 1e-6):
        f = lambda t: 2/pi*log(1+h*sqrt(pi*sin(t)/2)/cos(t))
        excess = integral(f, 0, pi/2-h) + integral(f, pi/2-h, pi/2)
        ratio = excess / (h*log(1/h))
        assert 0 < ratio < 2
        print(f"{h:.1e}  {ratio:.7f}")


def kernel_tests():
    print("R, g(i) from truncated seed, half weighted norm, upper functional")
    for R in (1e3, 1e4, 1e6, 1e8):
        d = 8*log(R)/R
        K = 3*log(R)/d
        assert K < R
        # The beta integral in u gives the scaled modified Bessel I_0.
        seed = lambda u: sqrt(2/pi)*exp(-d*u)*i0e((1-d)*u/2)
        mass = integral(lambda u: exp(-u)*seed(u), 0, min(K, 60))
        assert abs(mass-1/sqrt(pi*(1+d))) < 1e-9
        f = lambda w: w/(pi*(1+w*w)*sqrt(d*d+w*w))
        weighted = integral(f, 0, d)+integral(f, 1, float("inf"))
        weighted += integral(lambda t: f(exp(t))*exp(t), log(d), 0)
        assert abs(weighted-acos(d)/(pi*sqrt(1-d*d))) < 1e-9
        func = -log(mass)+weighted
        assert 0 < func-(1+log(pi))/2 < d
        print(f"{R:.0e}  {mass:.10f}  {weighted:.10f}  {func:.10f}")


def deformation_test():
    # Independent flow discretization and exact piecewise-constant transfers.
    def transfer(values, k2):
        step = 1/(len(values)-1)
        root = np.sqrt(complex(k2))
        v = np.array([1, 0], dtype=complex)
        for p in (values[:-1]+values[1:])/2:
            g = np.sqrt(complex(p*p-k2))
            a = np.array([[1j*root, -p], [-p, -1j*root]])
            b = step if abs(g) < 1e-10 else np.sinh(step*g)/g
            v = np.cosh(step*g)*v+b*(a@v)
        return -v[1]

    print("Smooth symmetric seed: cells, max transfer-shift discrepancy")
    prev = None
    for n in (128, 256, 512):
        grid = np.linspace(0, 1, n+1)
        seed = 0.5+0.2*np.cos(2*pi*grid)

        def primitive(values):
            return cumulative_trapezoid(values, dx=1/n, initial=0)

        def rhs(t, p):
            u = 2*primitive(p)
            left = np.sinh(u)
            right = np.sinh(u[-1]-u)
            return (right*primitive(left)+left*primitive(right[::-1])[::-1])/np.sinh(u[-1])

        time = 2.25
        sol = solve_ivp(rhs, (0, time), seed, rtol=1e-11, atol=1e-13)
        assert sol.success
        final = sol.y[:, -1]
        assert min(final) > 0
        err = max(abs(transfer(final, k*k)-transfer(seed, k*k-time))
                  for k in (0, 1.5, 2.5))
        assert err < 1e-3 and (prev is None or err < 0.35*prev)
        prev = err
        print(f"{n}  {err:.5e}")


if __name__ == "__main__":
    exponents()
    clip_tests()
    exit_tests()
    pointwise_tests()
    kernel_tests()
    deformation_test()
