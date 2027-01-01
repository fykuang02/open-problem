"""Gauss-Hermite check of finite-volume derivatives for six first steps."""
import numpy as np
from itertools import combinations_with_replacement
from math import log,sqrt,pi,factorial,prod
from collections import Counter
p=7/3
u=p/(p-1)
b=0.65  # diagnostic only, not the critical point
def test(order):
    x,w=np.polynomial.hermite.hermgauss(order)
    x=x*sqrt(2)
    w=w/sqrt(pi)
    pts=np.array(list(combinations_with_replacement(range(order),6)))
    mult=[720//prod(factorial(m) for m in Counter(seq).values()) for seq in pts]
    mass=w[pts].prod(axis=1)*mult
    assert abs(mass.sum()-1)<1e-12
    env=x[pts]
    def value(t,v,full=False):
        E=np.exp(t*env-t*t/2)
        s=E.sum(axis=1)
        X=np.log(s/6)
        tilt=mass*np.exp(v/(v-1)*X)
        M=tilt.sum()
        if not full: return (v-1)*log(M)
        I=((E/s[:,None])**2).sum(axis=1)
        return p*b*(tilt*I).sum()/M,log(M)-(p-1)*(tilt*X).sum()/M
    h=1e-5
    gb,gu=value(b,u,True)
    db=(value(b+h,u)-value(b-h,u))/(2*h)
    du=(value(b,u+h)-value(b,u-h))/(2*h)
    print("nodes per coordinate",order,"beta and u errors",f"{abs(db-gb):.3g}",f"{abs(du-gu):.3g}")
    assert abs(du-gu)<1e-7
    return abs(db-gb)
err=[test(q) for q in (4,6,8,10,12)]
assert err[-1]<min(err[0],1e-6)
