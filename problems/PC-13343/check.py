"""Explicit sufficient thresholds, corner energy and spectral lower witness."""
from math import exp, pi, log, sqrt, atan
from scipy.integrate import quad


def bounds(N, L):
    t = exp(-L)
    n = N-1
    pairs = N*n/2
    onepair = 2*pi/L+8/L**2
    mass = (pi+16*t)/L+4*t*t
    assert 2*n*(onepair+mass) < 1
    suff = 2*n*onepair/(1-2*n*mass)
    assert 0 < suff < 1
    # Pair spectral upper bounds divided by t^2 to avoid underflow.
    w = 2/(1+2*t)
    lower = pairs*w*w/(pairs*w*w+2/pi*(L+1)+2*n*w)
    return suff, lower, pairs*onepair/(1-pairs*mass)


for n in (2, 3, 4, 8, 16, 32):
    L = 25*(n-1)
    step, low, high = bounds(n, L)
    print("N", n, "log(1/t)", L, "upper increment %.7f" % step)
print("N=4, deficit divided by 12 pi/log(1/t), lower and upper bounds")
for L in (100, 300, 1000, 3000, 10000):
    _, low, high = bounds(4, L)
    print("%5d %.7f %.7f" % (L, low*L/(12*pi), high*L/(12*pi)))
    assert low < high
assert .99 < low*L/(12*pi) < high*L/(12*pi) < 1.01


def spectral(L):
    t = exp(-L)
    w = 2*t/(1+2*t)

    def density(k):
        return 2*t*k*k/(pi*(1+k*k)*((1+t)**2+t*t*k*k))

    def integral(f):
        # Logarithmic momentum includes scales 1 and 1/t.
        return quad(lambda x: f(exp(x))*exp(x), -35, L+40,
                    epsabs=1.e-12, points=[0., L], limit=400)[0]

    def continuum(s):
        return t/((1+2*t)*(s+1)*(1+t+t*s))

    mass = integral(density)
    assert abs(mass+w-1) < 2.e-11
    I = integral(lambda k: density(k)/t/(1+k*k))
    assert abs(I-continuum(1)/t) < 1.e-11
    II = integral(lambda k: density(k)/t*continuum(sqrt(2+k*k))/t)
    assert I <= 1 and II <= 2*(L+1)/pi
    # Compare the explicit continuum resolvent to a direct transform.
    for s in (1.25, 3.0, 5.5):
        test = integral(lambda k: density(k)/t/(s*s+k*k))
        assert abs(test-continuum(s)/t) < 1.e-10
    print("log(1/t) %2d I1/t %.7f I2/(2t^2 L/pi) %.7f" %
          (L, I, II*pi/(2*L)))


for L in (1, 4, 12, 32):
    spectral(L)
