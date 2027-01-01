"""Exact finite-state drift tests, plus finite-area stationary comparison."""
from itertools import combinations
from fractions import Fraction as F
import numpy as np

def partitions(n,k=1):
    if n==0:
        yield ()
    for t in range(k,n+1):
        for rest in partitions(n-t,t):
            yield (t,)+rest

def jumps(s,A):
    for i,j in combinations(range(len(s)),2):
        t=list(s)
        t[i]+=t.pop(j)
        yield tuple(sorted(t)),F(1,A)
    for i,k in enumerate(s):
        if k>1:
            t=[1]+list(s)
            t[i+1]-=1
            yield tuple(sorted(t)),F(1)
def obs(s,A,z):
    h=[(1-z**k)/(1-z) for k in s]
    return sum(k*k for k in s),sum(k**3 for k in s),sum(h)/A,sum(v*v for v in h)/A**2
A=8
last=0
for n in range(1,19):
    ps=list(partitions(n))
    ix={p:i for i,p in enumerate(ps)}
    Q=np.zeros((len(ps),len(ps)))
    z=F(4,5)
    o=[obs(p,A,z) for p in ps]
    for i,p in enumerate(ps):
        drift=[F(0)]*3
        for t,r in jumps(p,A):
            j=ix[t]
            Q[i,j]+=float(r)
            Q[i,i]-=float(r)
            for l in range(3):
                drift[l]+=r*(o[j][l]-o[i][l])
        s2,s3,y,w=o[i]
        assert drift==[F(n*n-s2,A)-2*(n-len(p)),3*F(n*s2-s3,A)-3*(s2-n),
                       (1-z)/z*(y-F(len(p),A)-z*(y*y-w)/2)]
    mat=Q.T.copy()
    mat[-1]=1
    pi=np.linalg.solve(mat,np.eye(1,len(ps),len(ps)-1)[0])
    assert min(pi)>-1e-11 and max(abs(pi@Q))<1e-10
    mean=pi@np.array([len(p) for p in ps])/A
    assert mean>=last-1e-10
    last=mean
    if n in (4,8,12,16,18):
        print("A N partitions E[M] E[L1/N] bulk prediction",A,n,len(ps),
              round(float(mean),7),round(float(pi@np.array([p[-1]/n for p in ps])),7),round(max(0,1-A/n),7))
print("Exact generator tests and invariant counts passed through N=18.")

# Check the threshold recurrence with the experimental shape factors.
from math import sqrt
for kappa in (0.8,0.95,0.99):
    c=1.
    for k in range(4,101):
        c*=kappa*sqrt((k-3)/k)
        assert abs(c-kappa**(k-3)*sqrt(6/(k*(k-1)*(k-2))))<2.e-15
    for n in [100,1000,10000]:
        m=n//10
        s=2*m
        # Synthetic mean counts of a single cluster uniformly distributed
        # on the upper half, with remaining mass in isolated swimmers.
        count=[float(k>n//2)*2/n for k in range(n+1)]
        flux=sum(max(0,sqrt(k)*count[k]-kappa*sqrt(k-3)*count[k-1])
                 for k in range(m+1,n+1))
        bound=(n*kappa**(s-m)/sqrt(m)+flux)/((1-kappa)*sqrt(s))
        assert bound>=1
        print("synthetic kappa N flux/sqrt(N) bound",kappa,n,round(flux/sqrt(n),6),round(bound,6))
