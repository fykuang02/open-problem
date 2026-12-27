import math
import numpy as np
from scipy.special import i0,k0,zeta
from scipy.integrate import quad
s=math.pi/math.sqrt(6)
a=1/(2*s)
B=s**3-zeta(3,1)
Q=(math.pi**4/15+2*s**4)/(2*a)+s*s/a**3
def profile(z):
    t=2*math.sqrt(z)
    return (math.log(z)+2*np.euler_gamma+2*k0(t)/i0(t))/4
def series(z):
    t=1.; H=0.; d=1.; b=0.
    for j in range(1,90):
        H+=1/j
        t*=z/j**2
        d+=t
        b+=H*t
    return b/(2*d)
for z in [.001,.1,1.,4.,10.,30.]:
    assert abs(profile(z)-series(z))<1e-12
    assert profile(z)>z/(2*(1+5*z/8))
for f in [lambda z:z/(2*(1+5*z/8)),series]:
    print("lower integral truncated at 60 %.9f"%quad(lambda z:math.exp(-z)*f(z),0,60,epsabs=1e-12)[0])
print("theta %.9f old %.9f new %.9f"%(-B/Q,s/4,s/4-B*B/(4*Q)))
