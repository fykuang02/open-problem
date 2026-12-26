"""Targeted checks. The continuum and long-time estimates are analytical."""
import numpy as np
from scipy.linalg import eig, expm, solve_continuous_lyapunov
from itertools import product
from math import log
from threadpoolctl import threadpool_limits

def costs(N,d,g,b,r,a):
    n=N-1
    def hop(i,j):
        m=j-i
        x=0 if i==0 else d
        y=g if j==n else d
        u=1-r**m
        val=b*x+max(a,2*m)+(y-x+b*u)**2/(4*u)
        if abs(x-y)>b*u:
            val=min(val,b*max(x,y)+2*m+a)
        if j==n:
            val=min(val,b*x+2*m+1)
        return val
    def weight(cuts):
        return max(hop(i,j) for i,j in zip(cuts,cuts[1:]))
    direct=hop(0,n)
    brute=min(weight([0]+[i+1 for i in range(n-1) if mask>>i&1]+[n])
              for mask in range(1<<(n-1)))
    short=min(direct,min(max(hop(0,i),hop(i,n)) for i in range(1,n)),
              max(hop(1,2),hop(n-1,n),min(hop(0,i) for i in range(1,n-1))))
    assert abs(brute-short)<1.e-12
    # Allow arbitrary backtracking among bridge nodes and close the bottleneck matrix.
    z=np.full((N,N),np.inf)
    for i in range(n):
        for j in range(i+1,N):
            z[i,j]=hop(i,j)
            if 0<i<j<n:
                z[j,i]=z[i,j]
    for k in range(N):
        z=np.minimum(z,np.maximum(z[:,k,None],z[k,:]))
    assert abs(z[0,n]-short)<1.e-12
    if a>=4*N-2:
        assert short==2*N-1

def propagated(N,t):
    # A nonresonant frozen fibre. Use an eigenvector test and the exact integrated
    # Lyapunov equation as independent checks of the power 2N-1.
    h=np.diag(np.arange(N)*1.0).astype(complex)
    h+=t*(np.eye(N,k=1)+np.eye(N,k=-1))
    h[-1,-1]-=.5j*t
    vals,vec=eig(h)
    v=vec[:,np.argmin(abs(vals))]
    width=t*abs(v[-1])**2
    assert abs(-2*(v.conj()@h@v).imag-width)<2.e-15
    assert np.linalg.norm(expm(-1j*h*2),2)<1+1e-12
    a=-1j*h
    q=solve_continuous_lyapunov(a.conj().T,-np.eye(N))
    assert q[0,0].real>0
    return width,q[0,0].real

with threadpool_limits(limits=1):
    cases=0
    for args in product(range(4,10),(.4,1.5,4.),(0.,-2.),(.6,3.),(0.,.5,.95),(.25,1.,2.,5.,11.,40.)):
        costs(*args)
        cases+=1
    print(cases,"ordered and backtracking tests passed")
    for N in (4,5,7,11):
        t=.01
        D=10.
        w=[0]+[(64*D/t)**(j-1)*8**(j*j-1) for j in range(1,N+1)]
        for j in range(1,N):
            r=w[j]/w[j+1]
            fac=3*D/t*r+r*r
            if j>1:
                fac+=r*(w[j]/w[j-1])
            if j+2<=N:
                fac+=w[j]/w[j+2]
            assert fac<.5
    print("weighted absorption OK")
    vals=np.array([propagated(4,t) for t in (.18,.09,.045)])
    rates=np.log(vals[-1]/vals[-2])/log(2)
    assert abs(rates[0]+7)<.1 and abs(rates[1]-7)<.1
    print("frozen chain doubling powers near 7 verified")
    for beta,g in [(1.,.02),(5.,.002),(10.,.001)]:
        v=2*np.pi*np.arange(1,100001)/beta
        c=2*g*v/(v*v-g*g)
        lam=beta/2
        # The area of the real half-line covariance is exactly 1/g.
        residual=1/g-lam/np.tan(beta*g/2)-sum(c/v)
        assert abs(residual)<g*beta**2/1.e5
        assert sum(c/v)<g*beta**2
    print("Matsubara area and tail checks passed")
