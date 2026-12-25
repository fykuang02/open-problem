"""Precision-stabilized determinant and ordinary singular values above the exceptional group."""
import numpy as np
import mpmath as mp
from scipy.integrate import quad
from threadpoolctl import threadpool_limits

a=.22
phi=.7
theta=1.74

def determinant(N,x,y,prec):
    with mp.workdps(prec):
        E=mp.mpc(str(x),str(y))
        z=mp.exp(mp.j*mp.mpf(str(phi)))
        q=mp.exp(mp.j*mp.mpf(str(theta))/N)
        d,e=mp.mpf(1),mp.mpf(0)
        for i in range(N):
            d,e=(E-z)*d-mp.mpf(str(a))**2*e,d
            z*=q
        return float(mp.log(abs(d))/N)

def test(x,y,m):
    E=x+1j*y
    roots=[s for s in (np.arcsin(y),np.pi-np.arcsin(y))
           if phi<s<phi+theta and abs(x-np.cos(s))<2*a]
    assert len(roots)==m
    cuts=[phi,*roots,phi+theta]
    def growth(s):
        w=E-np.exp(1j*s)
        return np.arccosh(max(1.,(abs(w+2*a)+abs(w-2*a))/(4*a)))
    A=[quad(growth,l,r,epsabs=1e-11)[0]/theta for l,r in zip(cuts,cuts[1:])]
    p=sorted([np.arccos((x-np.cos(s))/(2*a)) for s in roots])
    def cost(l,r):
        return quad(lambda t:abs(np.log(abs(E-2*a*np.cos(t)))),l,r)[0]/theta
    if m==1:
        # The other intersection lies outside the horizontal segment.
        assert abs(x+np.sqrt(1-y*y))>2*a
        C=min(*A,cost(0,p[0]),cost(p[0],np.pi))
    else:
        # The positive-real crossing comes first in position and last in momentum.
        C=min(A[1],min(A[0],cost(p[1],np.pi))+min(A[2],cost(0,p[0])))
    print("m",m,"predicted loss %.9f"%(2*C))
    for N in (96,192,384,768):
        M=np.diag(E-np.exp(1j*(phi+theta*np.arange(N)/N)))
        M-=a*(np.eye(N,k=1)+np.eye(N,k=-1))
        s=np.linalg.svd(M,compute_uv=False)[::-1]
        bulk=sum(np.log(s[m:]))/N
        logdet=determinant(N,x,y,130)
        assert abs(logdet-determinant(N,x,y,220))<1e-10
        loss=bulk-logdet
        print(N,"sqrt(N) edge %.6f loss %.9f"%(s[m]*np.sqrt(N),loss))
        assert .08<s[m]*np.sqrt(N)<3
    assert abs(loss-2*C)<.014
    assert abs(bulk-np.log(a)-sum(A))<.014

with threadpool_limits(limits=1):
    test(.43,.92,1)
    test(.017,.975,2)
