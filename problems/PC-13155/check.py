"""Exact discrete modes for identical springs and numerical modes for layered stiffness."""
import numpy as np
from math import pi,exp

def profile(t):
    return sum((8/(n*pi)**2)*exp(-pi*pi*n*n*t) for n in range(1,601,2))

def crossing(f,target):
    lo = 0.
    hi = 1.
    while f(hi)>target:
        hi *= 2
    for i in range(60):
        mid = (lo+hi)/2
        if f(mid)>target: lo=mid
        else: hi=mid
    return (lo+hi)/2

# b = 1, zeta = 1.  At s=0.00005 the tail from n>600
# is at most exp(-pi**2*600**2*s), since weights sum to one.
s1,s2 = crossing(profile,.98),crossing(profile,.01)
assert s1>0.00005
print("continuum", '%.11f %.11f %.11f'%(s1,s2,s2-s1))
for L in (32,64,128,256):
    for kind in ('uniform','layered'):
        j = np.arange(1,L,dtype=float)
        a = np.ones_like(j) if kind=='uniform' else np.where((j%2)==1,0.4,1.6)
        # The symmetric matrix is D^{1/2}(-Delta)D^{1/2}, D=1/a
        sub = -1/np.sqrt(a[1:]*a[:-1])
        K = np.diag(2/a)+np.diag(sub,k=1)+np.diag(sub,k=-1)
        lam,P = np.linalg.eigh(K)
        def v(t):
            return (P@(np.exp(-t*lam)*(P.T@np.sqrt(a))))/np.sqrt(a)
        def stress(t):
            return v(t).sum()/L
        assert abs(stress(0)-(1-1/L))<1e-12
        if kind=='uniform':
            odd = j[::2]
            coeff = 2/(L*np.tan(pi*odd/(2*L)))**2
            for t in (1.,L,L*L/2):
                assert abs(stress(t)-coeff@np.exp(-4*t*np.sin(pi*odd/(2*L))**2))<2e-12
        t1 = crossing(stress,.98-.99/L)
        t2 = crossing(stress,.01)
        duration = t2-t1
        E = (a@(v(t1)**2-v(t2)**2))/(2*L)
        diff = a*(v(t1)-v(t2))
        u = np.r_[0.,-np.cumsum(diff)]
        u -= u.mean()
        assert np.mean(u*u) <= duration*E
        # One bad site at the seam. Check the tapered version (3).
        r = L//16
        budget = np.sum(diff)/L - np.sqrt((diff@diff)*(1+2*r))/L
        lower = max(budget,0)**2*L*r/(2*E)
        # The residual seam has excess zero. R >= mean excess >= .01.
        upper = E*L*L/(4*.01**2)
        assert 0 < lower <= duration <= upper
        print(kind,L,'scaled interval %.9f, bounds %.9f %.6f'%(duration/L**2,lower/L**2,upper/L**2))
        if L==256:
            assert abs(duration/L**2-(s2-s1))<.004
