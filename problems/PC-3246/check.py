"""Check the interacting force identity and the free-particle response."""
from math import exp, cosh, sinh
import numpy as np

# Torus equilibrium quadrature for two particles.
x=2*np.pi*np.arange(180)/180
r=x[:,None]-x[None,:]
for g in (-3.,.5,2.):
    weights=np.exp(-g*np.cos(r))
    weights/=weights.sum()
    for q in (1,2,4):
        V=np.cos(q*x[:,None])+np.cos(q*x[None,:])
        LV=-q*q*V-g*q*np.sin(r)*(np.sin(q*x[:,None])-np.sin(q*x[None,:]))
        lhs=np.sum(weights*LV**2)
        rhs=q**4+np.sum(weights*(1-np.cos(q*r))*q*q*(-g*np.cos(r)))
        assert abs(lhs-rhs)<1e-10
    print('torus force identity at interaction cosine coefficient',g,'passed')

# Duhamel differentiation in a free one-particle Fourier basis.
# The static drift maps mode p to p-q with coefficient q*p/sqrt(2)
# in units D=1. Include the derivative of the initial density.
for k,t in [(1,.4),(2,.3),(3,.07)]:
    for q in [0.125, .5, 1, 2, 4]:
        z=k*q*t
        base=exp(-t*(k*k+q*q/4))
        b=base*cosh(z)
        B=(1+exp(-q*q*t))/2
        G=(1+exp(-4*t*k*k))/2
        C=b+base*t*q*q/2*sinh(z)/z
        integral=0
        for p in (q/2+k,q/2-k):
            a=p*p
            d=(p-q)**2
            integral+=0.5*q*p*(exp(-t*d)-exp(-t*a))/(a-d)
        assert abs(C-b-integral)<1e-12
        H=1+t*q*q/2-1/B
        assert (C-b/B)**2<=H*(G-b*b/B)+1e-12
        assert H<=t*t*q**4/4-(1-exp(-q*q*t))**2/(4*B)+1e-12
    print('response derivative and two inequalities passed at k, t',k,t)
