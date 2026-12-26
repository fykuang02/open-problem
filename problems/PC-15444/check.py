import numpy as np
from math import comb,log
from fractions import Fraction as Q
from scipy.sparse.csgraph import connected_components
from itertools import product

for d in range(3,9):
    C=Q(d,2)/(1-Q(1,2**d))
    for k in range(d+1):
        for r in range(d,2*d-k+1):
            law=[Q(comb(k,i),2**k) for i in range(k+1)]
            assert sum(i*p for i,p in enumerate(law))<=C*sum(p for i,p in enumerate(law) if r+i!=d)
    print('dimension, limiting upper tie fraction',d,C/(C+d))

rng=np.random.default_rng(20261)
# Symmetric tie generator and directed strict moves on a small ring.
states=np.array(list(product((-1,1),repeat=6)))
bonds=np.array([1,1,-1,1,1,1])
energy=-(states*np.roll(states,-1,axis=1))@bonds
for i in range(25):
    z=rng.exponential(size=len(states))
    z/=z.sum()
    for j in range(6):
        flip=np.arange(len(states))^(1<<j)
        w=z[flip]
        loss=energy[flip]-energy
        P=loss<0
        T=loss==0
        q=z[P].sum()
        tie=.25*((z-w)*np.log(z/w))[T].sum()
        flux=z*(P+.5*T)
        Hp=-(flux[flip]-flux)@np.log(z)
        assert Hp>=tie+q*log(q)-1.e-12
print("Verified 150 sitewise entropy inequalities")

count=0
for m in range(1,6):
    X=np.array(list(product((-1,1),repeat=m)))
    for field in product((-2,0,2),repeat=m):
        E=-(X[:,1:]*X[:,:-1]).sum(axis=1)-X@field
        rates=np.zeros((len(X),len(X)))
        for i in range(m):
            for j,v in enumerate(E):
                to=j^(1<<i)
                rates[j,to]=float(E[to]<v)+.5*float(E[to]==v)
        n,s=connected_components(rates,connection='strong')
        for j in range(n):
            idx=np.where(s==j)[0]
            if np.any(rates[idx][:,s!=j]):continue
            R=rates[idx][:,idx]
            assert np.all(R==R.T)
            count+=1
            for i in range(m):
                if np.ptp(X[idx,i])==0:continue
                tie=np.count_nonzero(E[idx^(1<<(m-1-i))]==E[idx])
                assert tie>=2 and tie/len(idx)>=2.**(1-m)
print("Checked closed classes in pinned test systems",count)
