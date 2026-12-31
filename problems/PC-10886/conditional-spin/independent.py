"""Cross-checks independent of the submitted checker. Finite examples only."""
from itertools import product
from math import pi, sqrt, log
import os
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["MKL_NUM_THREADS"] = "1"
if not __debug__:
    raise RuntimeError("Run without -O or -OO. Checks require assertions.")
import numpy as np
from scipy.optimize import brentq
# Cube spins ordered in binary, and each internal edge tested once.
sigma = 2*((np.arange(256)[:, None] >> np.arange(8)) & 1) - 1
energy = sum(sigma[:, i] * sigma[:, i ^ s] for s in [1,2,4] for i in range(8) if i & s == 0)
beta=log(2)/2
free=np.exp(beta*energy)
def tilted(h, m):
    q=free*np.exp(h*m)
    return q/q.sum()
def verify(n):
    m=sigma[:,:n].sum(axis=1)
    h=brentq(lambda h: tilted(h,m)@m-n/2,0,2,xtol=1e-15)
    probs=tilted(h,m)
    t=m-n/2
    v=probs@t**2
    c3=probs@t**3
    c4=probs@t**4-3*v*v
    corr=c4/(8*v*v)-5*c3*c3/(24*v**3)
    print('marks',n,'h',h,'var',v,'corr',corr)
    p=np.bincount((m+n)//2,weights=probs)
    print('num  N*(ratio-1) N**2*rem   conditional variance fraction, target=1/4')
    for j in range(1,11):
        if j>=4:
            mid=3*n*(1<<j)//8
            bridge=p*p[::-1] if 2*mid==len(p)-1 else p[2*mid-len(p)+1:]*p[2*mid-len(p)+1:][::-1]
            y=2*(np.arange(len(bridge))-(len(bridge)-1)/2)
            varc=(bridge@y**2)/bridge.sum()/(v*(1<<j))
        p=np.convolve(p,p)
        if j>=4:
            N=1<<j
            ratio=sqrt(2*pi*v*N)*p[3*n*N//4]/2
            print('%4d %+.9f %+.9f %.9f'%(N,N*(ratio-1),N*N*(ratio-1-corr/N),varc))
    assert abs(N*(ratio-1)-corr)<.001
    assert abs(varc-.25)<.001
    # All external-spin patterns modulo the sum of the three exterior
    # neighbors at each cube vertex. These realize every effective field.
    fields=np.array(list(product([-3,-1,1,3],repeat=8)),float)
    for H in [0.,h]:
        lo,hi=1e6,0
        for chunk in np.array_split(fields,64):
            weight=np.exp(beta*(energy+chunk@sigma.T)+H*m)
            weight/=weight.sum(axis=1)[:,None]
            variances=weight@m**2-(weight@m)**2
            lo=min(lo,variances.min())
            hi=max(hi,variances.max())
        print('effective boundaries', len(fields), 'H', H, 'range of var',lo,hi, 'free-zero upper',tilted(0,m)@m**2)
        assert lo>0 and hi<=tilted(0,m)@m**2+1e-10
for n in [4,8]:
    verify(n)
