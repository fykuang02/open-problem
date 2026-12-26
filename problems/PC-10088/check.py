"""Finite-edge moment, three-particle conditional and variance checks."""
from math import pi, sqrt, log
from scipy.special import gammaincc
from scipy.integrate import quad
from itertools import combinations


def rho_pi(t, n):
    return gammaincc(n, t)


for n in (25, 100, 400, 1600):
    a = sqrt(n)
    mass = quad(rho_pi, 0, n, args=(n,), epsabs=1e-9, epsrel=1e-12)[0]
    d1 = a - mass/a
    d2 = mass/n - rho_pi(n, n)
    # Derivative along the real axis is PV plus the delta term.
    def cauchy_at(s):
        return -quad(rho_pi, 0, s*s, args=(n,), epsabs=1e-9, epsrel=1e-12)[0]/s
    dh = 1e-4
    radial = (cauchy_at(a+dh)-cauchy_at(a-dh))/(2*dh)
    assert abs(radial + rho_pi(n, n) - d2) < 1e-7
    assert abs(d1 - 1/sqrt(2*pi)) < 0.05/n
    assert abs(d2 - .5) < .5/a
    print('N=%4d  a+I1=%.8f  PV I2=%.8f' % (n, d1, d2))

outside = [1.9+2j, 4.5-2j, -3-6j, 10j, -8.5+3j]
inside = [[.3j, .2-.1j, -.4], [-.2, .4+.2j, .25j]]
a = 2.3


def score(points, split):
    val = sum(2*log(abs(x-y)) for x, y in combinations(points, 2))
    for x in points:
        val -= abs(x+a)**2
        for y in outside:
            if split and abs(y)>4:
                poly = x/y + x*x/(2*y*y)
                rem = log(abs(1-x/y))+poly.real
                assert abs(rem) <= abs(x/y)**3/(3*(1-abs(x/y)))
                val += 2*(rem - poly.real)
            else:
                val += 2*log(abs(x-y))
    return val


diff = [score(P, True)-score(P, False) for P in inside]
assert abs(diff[0]-diff[1]) < 1e-12
print('conditional score modulo an additive constant: OK')
for M in (4, 16, 64, 256):
    bound = sum(min(1, (k+1)/M)**2 * 2.0**(-k) for k in range(2, 500))
    assert M*M*bound <= 12
print('off-diagonal dyadic sum: OK')
