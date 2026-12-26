"""Thermal two-particle coefficient in Lieb-Liniger units."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
from math import pi, log, exp
from cmath import sqrt
from scipy.integrate import quad
from scipy.special import erfcx


def integrate(f, a, b, cuts=()):
    return sum(u*quad(lambda x: (f(x)/u).real, a, b, epsabs=2.e-10,
                      epsrel=2.e-12, points=cuts, limit=300)[0] for u in (1., 1j))


def averaged(r, w, a):
    h = sqrt(2*w)
    z = r/(2*h)
    return sqrt(pi)*h*((a*r-1)*erfcx(z+a*h)+erfcx(z))


def g(x, w):
    return exp_complex(-x*x/(4*w))/sqrt(4*pi*w)


from cmath import exp as exp_complex
for w in (1.0-2j, 1.0-10j):
    a = .6
    for r in (0., 1., 5.):
        direct = integrate(lambda y: a*exp(-a*y)*g(r+y, 2*w)*
                           (r+sqrt(2*pi*w)*erfcx((r+y)/sqrt(8*w))), 0., 80.)
        assert abs(direct-averaged(r, w, a)*g(r, 2*w)) < 2.e-9
print("Robin length average: direct and scaled erfc formulas agree")


def evaluate(v, c, t):
    w, a = 1-1j*t, c/2
    F = lambda y: exp_complex(-((v-y)**2/4)*(t/(t+1j)))
    I = integrate(lambda y: F(y)*averaged(t*abs(y), w, a), -20., 20.,
                  [-1., -t**-.5, 0., t**-.5, 1.])
    return g(v*t, 1+w)/g(v*t, w) - 2*I/(4*pi*sqrt(1+1j/t))


for v, c in ((0., .75), (1.3, 2.5), (-1., 10.)):
    linear = -integrate(lambda y: exp(-(v-y)**2/4)*abs(y)*c/(c+.5j*abs(y)),
                        -20., 20., [0.])/(2*pi)
    logterm = 2*exp(-v*v/4)/pi
    print("ray %.1f c %.2f linear %.7f %+.7fi expected log slope %.7fi" %
          (v, c, linear.real, linear.imag, logterm))
    last = None
    for t in (100, 1000, 10000, 100000, 1000000):
        residual = evaluate(v, c, t)-t*linear
        if last is not None:
            slope = (residual-last)/log(10)
            print(" t=%7d log slope %.7f %+.7fi" % (t, slope.real, slope.imag))
        last = residual
    assert abs(slope-1j*logterm) < 5.e-4
