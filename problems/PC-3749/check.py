"""Finite-volume check on 0<r<7. Mesh changes are diagnostics only."""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import exp1
from scipy.integrate import quad
P,loss,ns,sig=2.,1.,1.,.48
def w(r):return np.exp((P*ns*np.log1p(r*r/ns)-loss*r*r)/(2*sig**2))
def calc(n):
    h=7/n
    r=(np.arange(n)+.5)*h
    mass=h*r*w(r)
    x=np.arange(1,n)*h
    edges=x*w(x)/h
    diag=(np.r_[0.,edges]+np.r_[edges,0.])/mass+1/r**2
    off=-edges/np.sqrt(mass[:-1]*mass[1:])
    E,U=eigh_tridiagonal(diag,off,select="i",select_range=(0,3))
    b=r*np.sqrt(mass)
    a=(U.T@b)**2/(b@b)
    assert 0<sum(a)<=1+1.e-9 and min(a[:2])>0
    return np.r_[E[:2]*sig**2/2,a[:2]]
print("cells E0 E1 a0 a1")
vals=[calc(n) for n in (500,1000,2000)]
for n,x in zip((500,1000,2000),vals):
    print(n,*["%.7f"%z for z in x])
assert max(abs(vals[2]-vals[1]))<.0001
# Standard two-dimensional Brownian motion at time 1, radius at start 1.
cusp=quad(lambda s:s*np.exp(-s*s/2)*np.log(s),1,np.inf)[0]
assert abs(cusp-.5*exp1(.5))<1.e-12 and cusp>0
print("Brownian cusp %.9f"%cusp)
