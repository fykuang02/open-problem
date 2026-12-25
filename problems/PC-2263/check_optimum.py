"""Check the auxiliary-spin flux optimum and its logarithmic coefficient.

Run python check_optimum.py with NumPy and SciPy. Frequency is the
absolute Fourier variable. The dimension cutoff M includes n = 2,...,M.
The finite-M quadratures are checks, not certified error enclosures.
"""

import numpy as np
from scipy.integrate import quad
from scipy.linalg import solveh_banded
from scipy.special import exp1, roots_legendre


def jacobi(i, tau):
    """Lower band of L (1 - C C^T) L^T and transformed forcing L h."""
    q = np.exp(-tau / 2)
    band = np.zeros((2, len(i)))
    band[0] = 1 + (q*q*(i-1)*(i-3)-1)/(i+1)**2
    j = i[1:]
    band[1, :-1] = -q*(j-1)**2/(j*(j+1))
    return band, 6*np.exp(-tau*i/2)/(i+1)


def integrand(i, tau):
    band, rhs = jacobi(i, tau)
    if len(i) == 1:
        return rhs[0]**2/band[0, 0]
    sol = solveh_banded(band, rhs, lower=True, check_finite=False,
                        overwrite_ab=True)
    return np.sum(sol*rhs)


def dense_check(size, tau):
    """Compare against the quadratic-grid Fourier kernel directly."""
    i = np.arange(1., size)
    n = i + 1
    q = np.exp(-tau/2)
    k = np.empty((len(i), len(i)))
    for row, a in enumerate(n):
        for col, b in enumerate(n):
            lo, hi = abs(a-b)/2, (a+b)/2
            x = np.arange(lo+1, hi)
            k[row, col] = np.sum((x*x-lo*lo)*(hi*hi-x*x)
                                 * np.exp(-tau*x))/(a*b)

    gap = np.maximum(n[:, None]-i[None, :], 0)
    a = gap*q**gap
    b = a*gap/n[:, None]
    np.testing.assert_allclose(a @ a.T - b @ b.T, k, rtol=1e-12, atol=1e-12)
    c = np.linalg.solve(a, b)
    ell = np.eye(len(i)) - np.diag(q*(i[1:]-2)/(i[1:]+1), -1)
    band, rhs = jacobi(i, tau)
    j = np.diag(band[0]) + np.diag(band[1, :-1], -1)
    j += np.diag(band[1, :-1], 1)
    np.testing.assert_allclose(ell @ (np.eye(len(i))-c @ c.T) @ ell.T,
                               j, atol=2e-12)
    source = (n*n-1)*q**n
    np.testing.assert_allclose(ell @ np.linalg.solve(a, source), rhs,
                               atol=2e-12)
    np.testing.assert_allclose(integrand(i, tau),
                               source @ np.linalg.solve(k, source),
                               rtol=1e-9, atol=1e-10)


def finite(size, order):
    """Gauss integration on [0,1/M], then dyadic intervals up to 64."""
    i = np.arange(1., size)
    nodes, weights = roots_legendre(order)
    left, right, total = 0., 1/size, 0.
    while left < 64:
        half = (right-left)/2
        for node, weight in zip(nodes, weights):
            total += half*weight*integrand(i, left+(node+1)*half)
        left, right = right, 2*right
    return total/144


def continuum():
    """Test f - C g = h and g = C^* f by independent integration."""
    def scaled_f(x):
        return 6 - 4*x*np.exp(x)*exp1(x)

    def scaled_g(x):
        return 6 + 2*x - 2*x*(x+4)*np.exp(x)*exp1(x)

    def integrate(function, lo, hi):
        return quad(function, lo, hi, epsabs=2e-11, epsrel=2e-11)[0]

    errors = []
    for x in [0.001, 0.03, 0.25, 1., 4., 12.]:
        def adjoint(t):
            y = x/t
            if y > 600:
                return 0.
            return 2*t*np.exp(x-y)*scaled_f(y)

        cg = integrate(lambda t: 2*t*t*scaled_g(x*t), 0, 1)
        cf = integrate(adjoint, 0, 1)
        errors += [abs(scaled_f(x)-cg-2), abs(scaled_g(x)-cf)]
    c0 = integrate(lambda x: 2*np.exp(-x)*scaled_f(x), 0, 80)
    print(f"Continuum residual {max(errors):.3e}   integral {c0:.12f}")
    assert max(errors) < 1e-9 and abs(c0-8) < 1e-9


if __name__ == "__main__":
    for m in (2, 5, 11, 18):
        for freq in (0., 0.01, 0.3, 2.):
            dense_check(m, freq)
    print("Dense Fourier and Jacobi identities passed")
    continuum()
    print("    M        optimum      quadrature change     log slope")
    prev = None
    for m in (2, 8, 32, 128, 512, 2048, 8192, 32768):
        value = finite(m, 12)
        change = abs(value-finite(m, 8))
        assert change < 2e-8
        if prev is None:
            assert abs(value-1/12) < 1e-11
            slope_label = "n/a"
        else:
            slope = (value-prev)/np.log(4)
            assert value > prev
            slope_label = f"{slope:.10f}"
        print(f"{m:5d}   {value:14.10f}    {change:14.3e}   {slope_label:>14}")
        prev = value
    print(f"Predicted limiting slope 1/18 = {1/18:.10f}")
    assert abs(slope-1/18) < 3e-5
