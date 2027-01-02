"""Uniformized conditional count moments on the periodic two by two lattice."""
from itertools import product
from math import exp
import numpy as np

sites=4
states=[s for s in product(range(3),repeat=sites)
        if min(s)==0 and all(abs(s[i]-s[i^j])<=1 for i in range(sites) for j in (1,2))]
n=len(states)
P=np.zeros((n,n))
marks=np.zeros((sites,n,n))
for a,s in enumerate(states):
    for i in range(sites):
        ok=all(s[i]<=s[i^j] for j in (1,2))
        t=list(s)
        t[i]+=ok
        b=states.index(tuple(x-min(t) for x in t))
        P[a,b]+=1/sites
        if ok:
            marks[i,a,b]+=1/sites
M=P.T-np.eye(n)
M[-1,:]=1
pi=np.linalg.solve(M,np.eye(n)[-1])
assert np.max(abs(pi@P-pi))<1.e-12 and np.min(pi)>0
p=pi@marks.sum(axis=(0,2))
print('size',n,'stationary acceptance',round(p,9))
prev=np.zeros((sites,sites))
for time in (.5,1.,2.,4.,12.,40.):
    lam=sites*time
    weight=exp(-lam)
    acc=0.
    mean=np.zeros((n,sites))
    raw=np.zeros((n,sites,sites))
    u=np.zeros_like(mean)
    B=np.zeros_like(raw)
    for k in range(int(3*lam+120)):
        mean+=weight*u
        raw+=weight*B
        acc+=weight
        cross=np.einsum('iab,bj->aij',marks,u)
        B=np.einsum('ab,bij->aij',P,B)+cross+cross.transpose(0,2,1)+marks.sum(axis=2).T[:,:,None]*np.eye(sites)
        u=P@u+marks.sum(axis=2).T
        weight*=lam/(k+1)
    assert abs(acc-1)<1.e-12 and np.max(abs(pi@mean-p*time))<1.e-10
    C=np.einsum('a,aij->ij',pi,raw-mean[:,:,None]*mean[:,None,:])
    v=C[0,0]
    S=C[0,1:].sum()
    assert np.min(C-prev)>-1.e-9 and v<=p*time+1.e-9
    assert v+S>=p*p*time-1.e-9 and S>=p*p*time/2-.25-1.e-9
    assert 2*(v-C[0,1])<=1+1.e-9
    prev=C
    print('T, diagonal/T, sum_off/T, sum_all/T:',time,*[round(vv/time,9) for vv in (v,S,v+S)])
