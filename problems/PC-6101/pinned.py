"""Finite tree check before continuation, and an enclosure for sine weights."""
import numpy as np
from math import pi,sqrt
for x in [[27,9,3,1],[48,12,4,1]]:
    N=x[0]
    a=np.arange(N)
    r=sum(a[:,None]//m==a//m for m in x[1:-1])
    q=np.array([1,3,5])
    f=np.array([5,-2,7])
    Q=q[r]
    F=f[r]
    np.fill_diagonal(Q,0)
    np.fill_diagonal(F,0)
    M=np.diff(x)
    def hat(k):
        return -x[k]*q[k-1]-M[k:] @ q[k:]
    for k in range(1,len(x)):
        eta=np.zeros(N,dtype=int)
        eta[:x[k]]=1
        eta[x[k]:2*x[k]]=-1
        e=eta[:,None]+eta
        Y=F*e
        J=np.arange(len(M))
        t=M+(J==k-1)*x[k]+(J>=k)*M
        b=np.array([(hat(i+1)+hat(max(k,i+1)))*f[i]-
                    np.minimum(q[i],q) @ (t*f) for i in J])
        actual=Q @ Y + Y @ Q
        np.fill_diagonal(actual,0)
        expect=b[r]*e
        np.fill_diagonal(expect,0)
        assert np.array_equal(expect,actual)
    print(x,"all levels match")
# D=7, u=w=1. Drop any multi-index with one component > K.
D,K=7,39
v={0:1.0}
for i in range(D):
    h={}
    for j in range(1,K+1,2):
        for r,y in v.items():
            h[r+j*j]=h.get(r+j*j,0)+8*y/(pi*j)**2
    v=h
for gamma in [0,4,10]:
    assert (pi**2*D)>gamma**2/3
    s=sum(p/sqrt(pi*pi*r+2*gamma**2/3) for r,p in v.items())
    err=(1-sum(v.values()))/(pi*(K+2))
    print(gamma,round(s,9),round(s+err,9),"truncation interval (rounded)")
