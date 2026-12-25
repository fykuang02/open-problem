"""Independent checks for the thermal identity, J=hbar=1."""
import numpy as np
from scipy.integrate import quad
n=6
dim=2**n
H=np.zeros((dim,dim))
z=((np.arange(dim)[:,None]>>np.arange(n))&1)-.5
for w in range(dim):
    for j in range(n):
        k=(j+1)%n
        H[w,w]+=z[w,j]*z[w,k]
        if z[w,j]!=z[w,k]:
            H[w,w^(1<<j)^(1<<k)]+=.5
e,W=np.linalg.eigh(H)
ops=[W.T@(v[:,None]*W) for v in z.T]
omega=e[None,:]-e[:,None]
times,weights=np.polynomial.legendre.leggauss(50)
for beta in (1.,3.,8.):
    a=beta/2
    p=np.exp(-beta*(e-e[0]))
    p/=p.sum()
    filt=np.ones_like(omega)
    mask=abs(omega)>1.e-12
    filt[mask]=np.tanh(a*omega[mask])/(a*omega[mask])
    for j in range(n):
        coeff=p[:,None]*ops[j]*ops[0].T
        def trace(t):
            return np.sum(coeff*np.exp(-1j*omega*t))
        def smooth(t):
            return np.sum(coeff*np.cos(omega*t)*filt)
        lhs=sum(w*trace(1.5+1.2*s).imag for s,w in zip(times,weights))*1.2
        rhs=a*(smooth(2.7)-smooth(.3))
        assert abs(lhs-rhs)<3e-13
    for h in (.1,1.,3.):
        def fun(s):
            return 2/np.pi*np.log1p(2/np.expm1(np.pi*s/2))*np.cos(h*a*s)
        val=quad(fun,0,35,epsabs=1e-11,epsrel=1e-11,limit=500)[0]
        assert abs(val-np.tanh(a*h)/(a*h))<1e-9
    print("beta",beta,"all six separations and three kernel frequencies passed")
for power in (2,4):
    f=lambda u:np.exp(-u**power)
    u=1.
    d=.5*f(u/2)-f(u)
    residual=np.log(2*(d+f(u))/f(u))-.75*np.log(f(0)/f(u))
    assert (abs(residual)<1e-12)==(power==2)
    assert abs(f(u)+sum(2.**(-m)*(.5*f(u/2**(m+1))-f(u/2**m))for m in range(45)))<5e-14
    print("power",power,"log-identity residual %.6f"%abs(residual))
