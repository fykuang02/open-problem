"""Diagnostics for the scaled strip integrals and the equal-speed coefficient."""
import numpy as np
from math import pi,log
from numpy.polynomial.legendre import leggauss
# Test free density p=m*15/16*(1-y^2)^2 on [-1,1], with constant m on
# the symmetric rectangle [-1,1] x [1,2]. Test at xi=0, eta=1.5.
# Here D_+ is zero on the central slice and b vanishes.
eta=1.5
mass=.01
def primitive(x):
    return x*log(abs(x))-x
Kint=(primitive(3.5)-primitive(2.5)-primitive(.5)+primitive(-.5))/eta
def kernel_integral(delta):
    # Integrate the image and real logarithms exactly in theta.
    d=np.abs(delta)
    def A(x):
        return x*.5*np.log(x*x+d*d)-x+d*np.arctan2(x,d)
    return (A(3.5)-A(2.5)-A(.5)+A(-.5))/eta
def H(s):
    y=np.clip(s,-1.,1.)
    return mass*(.5+15/16*(y-2*y**3/3+y**5/5))
def p(s):
    return mass*(15/16)*np.maximum(0.,1-s*s)**2
x,w=leggauss(64)
def integrate(a,T):
    # Isolate kernel replacement: D_+ and projected density are frozen
    # at the central slice, t is retained exactly. This is not a field solver.
    total=np.zeros(2)
    for l,r in zip([-3,-1-a,0,1-a],[-1-a,0,1-a,3]):
        t=(l+r)/2+(r-l)*x/2
        K=kernel_integral(t/(4*T))
        total+=(r-l)/8*np.array([w@(K*(H(a+t)-mass*(t>0))),w@(K*t*p(a+t))])
    return total
assert abs(kernel_integral(0.)-Kint)<1e-13
for a in (-.65,.25,.8):
    B=a*mass*Kint/4
    e=[]
    for T in (8,16,32,64,128):
        val=integrate(a,T)
        e.append(np.max(abs(val-[B,-B])))
        assert val[0]*a>0>val[1]*a
        assert e[-1]*T<.02
    assert e[0]>14*e[-1]
    print("offset",a,"B",round(B,9),"frozen strip errors",*[f"{v:.3g}" for v in e])
# Independent radial integral of the translation error using a trigonometric change.
for n in (64,256):
    x,w=leggauss(n)
    t=(x+1)*pi/4
    value=2*w@(np.log1p(1/np.tan(t)**2)/np.cos(t)**2)*pi/4
    print("log integral error",n,round(abs(value-2*pi),8))
assert abs(value-2*pi)<1e-4
