"""Coefficient and root diagnostics for the two height calculations."""
import cmath
from math import pi, sqrt, exp, cos, log


def beta(w):
    return 2 / ((1-1j*w)*(2-1j*w))


def cubic(w):
    h = beta(w)
    a = 1/abs(h)
    D2 = 1/a + beta(2*w)*(h.conjugate()/abs(h))**2
    A = 1/(4*a*a*(1+1/a))
    B = 1/(4*a*a*D2)
    C = 1/(4*a**3) - (A+B/2)/a**2
    raw = ((1-1j*w)*(2-1j*w))**2*(1+2j*w)*(2+2j*w)
    assert abs(raw.real-(-4*w**6+18*w**4+30*w*w+8))<1.e-10
    assert C.real > (a-1)/(8*a**3*(1+a))
    # Evaluate log field + convolution directly at the quadratic ansatz.
    n = 128
    b = 0.002
    coeff = 0j
    for j in range(n):
        t = 2*pi*j/n
        v = a+b*cos(t)+b*b*(A+(B*cmath.exp(2j*t)).real)
        first = -abs(h)*b*cos(t)
        second = (B*(D2-1/a)*cmath.exp(2j*t)).real
        val = log(v/a)+first+b*b*(A+second)
        coeff += 2*val*cmath.exp(-1j*t)/(n*b**3)
    assert abs(coeff-C) < 1.e-5
    print("w %.2f, mean %.6f, real cubic %.7f" % (w,a,C.real))


def edge(R):
    lo, hi = 0., 2*pi/R
    for _ in range(72):
        w = (lo+hi)/2
        if R*w-cmath.phase(beta(w)) > pi:
            hi=w
        else:
            lo=w
    a = 1/abs(beta(w))
    assert abs(cmath.exp(-1j*R*w)*beta(w)+1/a)<1.e-12
    term = (R-1.5)**2*(a*exp(a-1)-1)
    assert abs(term-5*pi*pi/4)<200/(R-1.5)**2
    print("R", R, "scaled leading shift %.8f" % term)


if __name__=="__main__":
    for w in (0.03,0.2,0.6,1.,1.3): cubic(w)
    for R in (20,50,100,500): edge(R)
