"""Curvature of broadened peaks and exchange factors of the projected gas."""
from math import exp, sqrt, pi, log
from scipy.integrate import quad
from scipy.optimize import brentq

r1 = lambda x: sqrt(2)*x
r2 = lambda x: (2*x*x-1)/sqrt(2)
def overlap(*ratios):
    def density(x):
        y = sqrt(2/pi)*exp(-2*x*x)
        for f in ratios:
            y *= f(x)
        return y
    return quad(density, -10, 10)[0]

a1, a2 = 2*overlap(r1,r1), 2*overlap(r2,r2)
closed, opened = 2*overlap(r1,r1,r2)**2, 2*overlap(r2)**2
print("a1 %.7f a2 %.7f pair factors %.7f %.7f" % (a1,a2,closed,opened))
assert abs(closed-1/16)+abs(opened-1/4)<1.e-12

# mu=m=1, on-shell second-order angular averages with g set to one.
def ph(k):
    e = k*k/2
    w = sqrt(e*(e+2))
    return k**3*e/(w*(e+w)**3)/(2*pi)
def pair(k):
    return closed/2*k/(.25+k*k)**2/(2*pi)
A = quad(ph,0,float("inf"))[0]
B = quad(pair,0,float("inf"))[0]
ratio = (a2*a2*A+B)/(a1*a1*A)
print("inverse mass loss phonon %.9f pair %.9f ratio %.7f" % (A,B,ratio))
assert abs(ratio-13/16)<1.e-10
# Real part of the subtracted two-dimensional self energy.
E = 13.
h = .0001
open_loss = -opened/(4*pi)*(log(E+h/2)-log(E-h/2))/(2*h)
width = opened/2
assert abs(open_loss+width/(4*pi*E))<1.e-11
print("open/closed loss ratio %.8f" % (open_loss/B))

# A narrow resonance on a broader component with the same center.
for Z in (1.,.65,.25):
    poles = [(Z, .21), (1-Z, 1.5)]
    def g(t, j=0):
        return sum(w*(-1)**j*(2 if j==2 else 1)/(t+1j*l)**(j+1) for w,l in poles)
    def dA(t, y):
        return -(g(t-y/2,1)/(1-y/2*g(t-y/2))**2).imag/pi
    def peak(y):
        return brentq(lambda t:dA(t,y),-.05,.05,xtol=1.e-14)
    # Hilbert derivative computed from line intensities, without differentiating g.
    def integrand(t):
        return sum(w/(pi*l*(l*l+t*t)) for w,l in poles)
    derivative = 2*quad(integrand,0,float("inf"))[0]
    assert abs(derivative-g(0,1).real)<1.e-9
    predict = .5-g(0).imag/g(0,2).imag*derivative
    direct = (peak(h)-peak(-h))/(2*h)
    print("narrow weight %.2f peak predicted %.8f direct %.8f" % (Z,predict,direct))
    assert abs(predict-direct)<1.e-7
