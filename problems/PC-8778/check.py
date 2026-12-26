"""Analytical constants versus direct finite sums."""
import numpy as np
from math import pi,sqrt
from itertools import combinations

L=13
k=np.arange(L)*2*pi/L
w=np.exp(1j*np.outer(np.arange(L),k))/np.sqrt(L)
def pair(a,b):
    return w[:,a]*np.roll(w[:,b],-2)-np.roll(w[:,a],-2)*w[:,b]
for a,b in combinations(range(L),2):
    for c,d in combinations(range(L),2):
        x=np.vdot(pair(a,b),pair(c,d))
        y=0 if (a+b-c-d)%L else 4/L*abs(np.sin(k[a]-k[b])*np.sin(k[c]-k[d]))
        assert abs(abs(x)-y)<1.e-12
for a in combinations(range(L),4):
    rho=w[:,a]@w[:,a].conj().T
    mean=sum(rho[j,j].real*rho[(j+2)%L,(j+2)%L].real-abs(rho[j,(j+2)%L])**2
             for j in range(L))
    assert abs(mean-(16-abs(sum(np.exp(2j*k[list(a)])))**2)/L)<1.e-12
print("two-particle real-space and four-particle diagonal tests OK")
def sums(L):
    s=maximum=0.
    for b in range(2):
        c=abs(np.cos((np.arange(b,L,2)*pi+pi/4)/L))
        x=np.arange(2-b,L,2)*pi/L
        y=np.cos(x)
        a=np.abs(y[:,None]-y)
        np.fill_diagonal(a,np.inf)
        u=np.sin(2*x)
        ratio=np.abs(np.outer(u,u))/a/L
        maximum=max(maximum,ratio.max()/c.min())
        s+=np.sum(ratio**2)*sum(1/c**2)
    return s/L**3,L/maximum
for n in (13,43,127,509,1021):
    a,b=sums(n)
    print(n,"full sum and edge scale",round(a,6),round(b,6))
assert abs(a-1/12)<.002 and abs(b-3*sqrt(3)*pi**2/16)<.003
