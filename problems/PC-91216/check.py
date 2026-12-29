import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import airy,ai_zeros
from scipy.integrate import quad
def airy_moment(E):
    norm=airy(-E)[1]**2
    return 2**(1/3)*quad(lambda x: airy(x-E)[0]**2/(norm*x),0,50,epsabs=1e-11)[0]
def moment(ell,lam):
    h=ell**(-1/3)
    N=round(22/h)
    n=np.arange(1,N+1)
    d=ell+n+lam/h**2/n
    w,U=eigh_tridiagonal(np.zeros(N),.5/np.sqrt(d[1:]*d[:-1]),select='i',select_range=(N-3,N-1))
    g=U[:,::-1]/np.sqrt(d[:,None])
    return (g*g/n[:,None]).sum(0)/(g[1:]*g[:-1]).sum(0)/h
a=np.array([airy_moment(E) for E in -ai_zeros(3)[0]])
print('Airy',a.round(7))
assert np.all(np.diff(a)<0)
for ell in [1000,8000,64000]:
    v=moment(ell,0)
    print('ell',ell,'scaled velocities',v.round(7),'at lambda=0.05',moment(ell,.05).round(7))
assert abs(v-a).max()<.002
