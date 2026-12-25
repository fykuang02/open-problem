"""Independent quadratures for (O1), (T1), (T2), and the coefficient in (C1)."""
from math import cos, exp, log, pi, sinh, tanh
from scipy.integrate import quad


def integral(f, a, b):
    return quad(f, a, b, epsabs=2e-12, epsrel=2e-11, limit=200)[0]


def F(x):
    if abs(x) < 0.01:
        return x * (2/3 + x*x * (-4/45 + x*x * (4/315 - 8*x*x/4725)))
    return 1/tanh(x) - x/sinh(x)**2


def ordered_loss(u):
    def at_difference(d):
        h = u*d
        # Center the displacement and use reflection symmetry.
        area = 2*integral(lambda y: (F(y + h/2) - F(y - h/2))**2,
                          0, h/2 + 24)
        return 2*(pi - d)/pi**2 * area
    return integral(at_difference, 0, pi)/32


def spectral_density(x):
    if x == 0:
        return 1/24
    z = exp(-abs(x))
    if z < 1e-5:
        # The n=1 contribution cancels in (T5).
        return x*x/24 * sum((n-1/n)*z**n for n in range(2, 6))
    return x*x/24 * (z/(1-z)**2 + log(1-z))


def spectral_loss(u):
    return 4 * integral(lambda x: spectral_density(x)*(sine_over_x(x, u))**2, 0, 40)


def sine_over_x(x, u):
    from math import sin
    return u/2 if x == 0 else sin(x*u/2)/x


def closed_loss(u):
    return ((1+u**(-2))*(pi*u/tanh(pi*u)-1) - pi**2/3)/24


def check_response():
    # At scaled time one, the coefficient of p^2 obtained from C1
    # equals four times the loss coefficient pi/72, divided by two.
    def real_part(p, a, v, w):
        return (cos(p*v) + cos(p*w) - cos(p*((1-a)*v+a*w))
                - cos(p*((1-a)*w+a*v)))
    # Tensor Gauss integration on the two sides of v=w.
    import numpy as np
    from numpy.polynomial.legendre import leggauss
    x, weights = leggauss(48)
    x = (1+x)/2
    weights = weights/2
    v = pi*x[:, None] - pi/2
    w = (v + pi/2)*x[None, :] - pi/2
    factors = ((v + pi/2) / (v-w)) * weights[:, None]*weights[None, :]/pi
    def response(p):
        value = 0.0
        for a, wt in zip(x, weights):
            integrand = (np.cos(p*v) + np.cos(p*w) - np.cos(p*((1-a)*v+a*w))
                         - np.cos(p*((1-a)*w+a*v)))
            assert abs(integrand[1, 11]-real_part(p, a, v[1,0], w[1,11])) < 2e-14
            value -= wt * np.sum(integrand*factors)
        return value
    p = 0.025
    c2 = (4*response(p/2)/(p/2)**2 - response(p)/p**2)/3
    print("C1 p^2 coefficient at u=1:", format(c2, ".10f"))
    assert abs(c2 - pi/36) < 1e-8


if __name__ == "__main__":
    print("u       ordered pair     torque spectrum    closed formula")
    for u in (0.05, 0.2, 1., 3., 10.):
        a, b, c = ordered_loss(u), spectral_loss(u), closed_loss(u)
        print(f"{u:5.2f}   {a:.11f}    {b:.11f}      {c:.11f}")
        assert max(abs(a-c), abs(b-c)) < 3e-10
    mass = 2*integral(spectral_density, 0, 40)
    print(f"Torque mass: {mass:.11f}")
    assert abs(mass - pi**2/12*(1/3 - pi**2/45)) < 2e-11
    check_response()
    print("All quadrature checks passed.")
