"""Compare elastic scattering, oscillator absorption and their asymptotic laws."""
from cmath import log, sqrt
from math import pi
from scipy.integrate import quad

speeds = (1., 1.8)
s = 2.6
P0 = sum(1/c**2 for c in speeds)/(8*pi)
C = sum(1/c**4 for c in speeds)/8


def P(w):
    z = w*w
    return P0+sum(z/c**4*(log((c*c-z)/z)+1j*pi) for c in speeds)/(8*pi)


def moment(u):
    a = sqrt(u)
    J = (log((1-a)/(1+a))+1j*pi)/(2*a)
    return 5*(1/3+u+u*u*J)


for r in (0., .3, 1.):
    g2 = s-r
    M0 = (1+s*P0)/(1+r*P0)
    B3 = C/4*(r/(1+r*P0))**2
    B6 = 5*pi*s/(8*M0)
    D3 = 10*C*g2/(3*pi*M0*(1+r*P0)**2)
    print("r %.2f B3 %.8f core acoustic coefficient %.8f" % (r, B3, D3))
    for w in (.14, .05, .015, .005, .001):
        z = w*w
        p = P(w)
        M = (1+s*p)/(1+r*p)
        u = z*M/M0
        I = moment(u)
        T = r/(1+r*p)-g2*z*I/(M0*(1+r*p)**2)
        density = 2*w/pi*(M/M0*I).imag
        ratio = -w*T.imag/4/(B3*w**3 if r else B6*w**6)
        tail = (density-D3*w**3)/(5*w**4)
        print("omega %.3g damping ratio %.7f corrected quartic ratio %.7f" %
              (w, ratio, tail))
        if w >= .05:
            def im_scattering(lam):
                a = r*M0*lam**2-s*z
                den = M0*lam**2-z+a*p
                return 5*lam**4*p.imag*abs(a/den)**2
            center, width = sqrt(u).real, sqrt(u).imag
            splits = [center+j*width for j in (-10,-1,0,1,10)]
            direct = quad(im_scattering, 0, 1, points=splits, epsabs=1.e-15,
                          epsrel=1.e-10, limit=400)[0]
            assert abs(direct+T.imag) < 1.e-7*direct
    assert abs(ratio-1)<.003 and abs(tail-1)<.003
