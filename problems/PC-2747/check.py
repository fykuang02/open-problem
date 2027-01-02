"""Check a lattice analog and the continuum threshold arithmetic."""
import numpy as np
from itertools import product
from math import erf, sqrt

# Small canonical interacting test with two orbitals per patch and a bridge.
L,N=5,4
basis=[x for x in product(range(N+1),repeat=L) if sum(x)==N]
idx={k:i for i,k in enumerate(basis)}
ops=np.zeros((L,L,len(idx),len(idx)))
for i,j in product(range(L),repeat=2):
    for k,x in enumerate(basis):
        if x[j]:
            y=list(x)
            y[j]-=1
            y[i]+=1
            ops[i,j,idx[tuple(y)],k]=sqrt(x[j]*y[i])
n=np.array(basis)
v=.15*n[:,2]+.37*(n[:,0]+n[:,4])+.25*(n*(n-1)).sum(axis=1)
for i in range(L):
    for j in range(i):
        v+=.29*n[:,i]*n[:,j]/(i-j)**3
for weak in (.03,.3,1):
    t=np.array([1.,weak,weak,1.])
    H=np.diag(v)
    for i,g in enumerate(t):
        H-=g*(ops[i,i+1]+ops[i+1,i])
    w,U=np.linalg.eigh(H)
    for T in (.2,1.,4.):
        p=np.exp(-(w-w.min())/T)
        state=(U*(p/p.sum()))@U.T
        avg=lambda F:np.trace(state@F)
        G=np.einsum('ijkl,lk->ij',ops,state)
        a,b,c=np.linalg.svd(G[:2,-2:])
        S=np.einsum('ij,ijkl->kl',a@c,ops[:2,-2:])
        X=(S+S.T)/2
        Y=(S-S.T)/2
        assert abs(avg(X)-b.sum())<1e-11
        nA,nB=n[:,:2].sum(axis=1),n[:,3:].sum(axis=1)
        M=avg(np.diag(nA*nB+.5*(nA+nB)))
        assert avg(X@X-Y@Y)<=M+1.e-11
        cap=1/sum(1/(2*t[i]*G[i,i+1]) for i in [1,2])
        f=np.array([1.,1.,cap/(2*t[2]*G[2,3]),0.,0.])
        Q=np.diag(n@f)
        comm=lambda A,B:A@B-B@A
        assert abs(avg(comm(Q,comm(H,Q)))-cap)<1.e-10
        assert b.sum()**2<=cap/T*avg(-Y@Y)+1.e-10
        upper=sqrt(M/(1+T/cap))
        assert b.sum()<=upper+1.e-10
        print('t,T,trace norm,cap bound',weak,T,round(b.sum(),5),round(upper,5))

# SI inputs. Each of four Gaussian peaks accounts for 5000 atoms.
hbar,kB=1.054571817e-34,1.380649e-23
m=164*1.66053906660e-27
thermal=hbar**2/(m*kB*50e-9)*1.e12
print('thermal area at 50 nK (um^2)', round(thermal,7))
f=.5
kappa=1.02
print('3 identical 1 um masks, threshold per mask',round(3/thermal/(kappa/f**2-1),4))
for sigma in (.30,.36,.45):
    for blur in (0.,.1,.25):
        a=0 if not blur else .8*blur
        def mass(mid,width):
            s=sqrt(2*(sigma*sigma+blur*blur))
            return 2500*sum(erf((mid+width/2-x)/s)-erf((mid-width/2-x)/s)
                            for x in [-4.5,-1.5,1.5,4.5])
        out=[]
        for dx in np.arange(1,161)/100:
            # Capture is smallest at either edge of the true interval.
            p=1 if not blur else .5*(erf((dx+a)/(sqrt(2)*blur))+erf(a/(sqrt(2)*blur)))
            R=sum(dx*dx*p/mass(mid,dx+2*a) for mid in (-3,0,3))
            out.append((R,dx))
        R,dx=max(out)
        print('sigma,blur,width,R,threshold',sigma,blur,round(dx,3),round(R,6),round(sqrt(kappa/(1+R/thermal)),5))
