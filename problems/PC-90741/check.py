"""Finite algebra checks only, no simulation of the continuum field."""
from fractions import Fraction as Q
from math import log,exp
# In 2D a heat kernel at time r has second moment 4r. Integrate
# 1 and 4r against exp(-q^2 r) dr for the two free moments.
for m in (Q(1,10),Q(1,100),Q(1,1000)):
    spec=[(m, Q(1,8)),(2*m,Q(1,3)),(Q(2),Q(7,9))]
    chi=sum(a/q**2 for q,a in spec)
    second=sum(4*a/q**4 for q,a in spec)
    assert second<=4*chi/m**2
    grad_sq=Q(3,2)
    R2=8*grad_sq/m**2
    assert chi-grad_sq*second/(2*R2)>=3*chi/4
print("spectral and block constants passed")
# Products and Abel summation in log coordinates, including uneven steps.
for N in (200,2000,20000):
    # log(1/t_n) <= n log 2
    ell=[.3*i+.07*(-1)**i for i in range(1,N+2)]
    assert all(l<=(i+1)*log(2) for i,l in enumerate(ell))
    r=[exp(x-y) for x,y in zip(ell,ell[1:])]
    w=[1/((n+1)*log(n+1)) for n in range(1,N+1)]
    S=0.
    total=0.
    for i,ratio in enumerate(r):
        S+=ratio
        total+=S*(w[i]-w[i+1] if i+1<N else w[i])
    assert abs(sum(x*y for x,y in zip(r,w))-total)<1.e-10
    assert S/N>=exp((ell[0]-ell[-1])/N)-1.e-12
    print("windows",N,"mean ratio",round(S/N,7),"weighted sum",round(total,7))
