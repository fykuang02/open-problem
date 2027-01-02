"""Finite-rim and projection checks for the scalar action."""
import numpy as np
from math import pi, cos
x,w=np.polynomial.legendre.leggauss(90)
s=1.5+x/2
# use the compact strip 1 to 2 and a normalized smooth current
j=np.exp(-1/((s-1)*(2-s)))
j*=0.5/(j@w/2)
def inward(R):
    return 1/R + np.sum(w*j/(R[...,None]+s),axis=-1)/2
for delta in (.01,.001,.0001):
    lo,hi=1.,2/delta
    for _ in range(80):
        c=(lo+hi)/2
        if inward(np.array(c))>delta: lo=c
        else: hi=c
    rc=(lo+hi)/2
    # quadrature on dyadic ranges
    val=0.
    l=1.
    while l<rc:
        r=min(2*l,rc)
        R=l+(r-l)*(1+x)/2
        val+=(r-l)/2*(w@(R*R*(inward(R)-delta)))
        l=r
    ratio=0.5*val*6*delta**2
    assert abs(rc*delta-1.5)<2*delta
    assert abs(ratio-0.5*1.5**3)<5*delta
    print("delta, relative radius, relative barrier",delta,rc*delta,ratio)
for theta in (pi/3,pi/2,2*pi/3):
    lam=pi/(2*(pi-theta))
    p=min(1.,lam)
    f=(2-3*cos(theta)+cos(theta)**3)/4
    lhs=6*f*w@(((1+x)/2)**(2-p)-((1+x)/2)**2)/2
    assert abs(lhs-f*2*p/(3-p))<2e-8
    print("lambda, radius-normalized ratio",lam,lhs/f)
