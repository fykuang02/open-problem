"""Kernel error and a noncommuting finite-width check."""
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh
from numpy.polynomial.legendre import leggauss

for c in (1e-1,1e-3,1e-5):
    t=1/c
    def integrand(u):
        return 2*u*np.exp(-u*u-u**3/np.sqrt(t)-c*np.sqrt(t)*u)
    slope=quad(integrand,0,min(16,np.sqrt(t)),epsabs=1e-12)[0]
    bound=np.exp(-t)+np.sqrt(np.pi)*(3/4/np.sqrt(t)+.5*c*np.sqrt(t))
    assert 0<=1-slope<=bound
    print(f'c {c:.0e} normalized slope {slope:.7f} deficit <= {bound:.7f}')

# Change variables x=1/u. Gauss weights represent x dx on (0,1).
nodes,weights=leggauss(128)
x=(nodes+1)/2
h=np.sqrt(weights*x/2)
M=np.diag(x*x)
E=np.diag(x**1.5)
g=2.
w=np.cos(2*np.pi*x)+.3
w/=np.linalg.norm(w)
W=g*np.outer(w,w)
L=M+E@W@E
assert np.linalg.norm(M@L-L@M)>1e-3
lam,U=eigh(L)
amp=(U.T@h)**2
assert lam[0]>0
for t in (10.,100.,1000.,10000.):
    z=1/t
    c=t*amp@np.exp(-lam*t)
    R=np.sum(amp/(lam+z))
    bound=np.sum(h*h/(x*x+g*x**3+z))
    assert R>=bound-1e-10
    def V(s):
        return np.linalg.solve(s*np.eye(len(x))+L,h)
    zz=z*(1+2j)
    diag=h/(zz+x*x)
    correction=(g*x**1.5*w/(zz+x*x))*(w@E@diag)/(1+g*np.sum(w*w*x**3/(zz+x*x)))
    assert np.linalg.norm(V(zz)-diag+correction)<1e-9
    print(f't {t:5.0f} tC {c:.6f} resolvent {R:.6f} lower {bound:.6f}')
