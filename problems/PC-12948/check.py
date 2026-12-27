"""Test the sharp tail constant by integrating in the rotated variable."""
from math import pi,sqrt,atan,erf,exp,hypot,cos,sin
from scipy.integrate import quad

def j(r): # normalized Gaussian expectation of |z-U|
    if r < 1.e-10:
        return 2/sqrt(pi)
    return (r+.5/r)*erf(r)+exp(-r*r)/sqrt(pi)

def normalized(T,R,a,delay):
    # theta = atan(T)+delay+t/R.  Align the long axis at t=0.
    D = pi/2-atan(T)
    lo,hi = -delay*R,(D-delay)*R
    def f(t):
        b = t/R
        c = cos(atan(T)+delay+b)
        y = hypot(R*sin(b),a*cos(b))
        z = hypot(R*cos(b),a*sin(b))
        return (1+T*T)*c*c*exp(-y*y)*j(z)/(sqrt(pi)*R)
    knots = [lo]+[x for x in (-20,-4,0,4,20) if lo<x<hi]+[hi]
    return sum(quad(f,l,h,epsabs=1.e-12)[0] for l,h in zip(knots,knots[1:]))

for T in (1.,10.,100.):
    D=pi/2-atan(T)
    upper = 1+D*(1+2/sqrt(pi))/sqrt(pi)
    for R in [1.,10.,500.]:
        for a in [0.,.3,.9]:
            for delay in (0.,D*.3,D*.7):
                assert normalized(T,R,a,delay)<=upper+1.e-8
    R = 100000*(1+T)
    near = normalized(T,R,0.,10/R)
    assert .999 < near < 1.0001
    print(f"T={T:g}, scaled grazing example={near:.7f}, upper={upper:.7f}")
print(f"necessary liminf coefficient={1/(8*pi**3):.9f}")
