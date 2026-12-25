"""Open spin-half tests for both signs. No transport extrapolation."""
import numpy as np
from itertools import combinations

def cross(a,b):
    return [a[i]@b[k]-a[k]@b[i] for i,k in ((1,2),(2,0),(0,1))]
def local(a,i,n):
    return np.kron(np.eye(2**i),np.kron(a,np.eye(2**(n-i-1))))
def test(n,J):
    S=[[local(a/2,i,n) for a in (np.array([[0,1],[1,0]]),
        np.array([[0,-1j],[1j,0]]),np.diag([1,-1]))] for i in range(n)]
    H=sum(J*a@b for x,y in zip(S,S[1:]) for a,b in zip(x,y))
    D=lambda x:1j*(H@x-x@H)
    j=[[J*a for a in cross(x,y)] for x,y in zip(S,S[1:])]
    Z=[x[2] for x in S]
    P=sum((i+1)*z for i,z in enumerate(Z))
    DP=D(P)
    q=lambda f:sum(f(k-i)*cross(S[i],S[k])[2] for i,k in combinations(range(n),2))
    Q=q(lambda r:1)
    edge=J*(Z[0]-Z[-1])/2
    residual=lambda x:np.abs(x).max()
    e=max(residual(DP-sum(a[2] for a in j)),residual(D(Q)-edge))
    f=lambda r:1/(1+r*r)
    pred=f(1)*edge
    for i,a in enumerate(j):
        for k,y in enumerate(S):
            if k in (i,i+1):continue
            r=min(abs(k-i),abs(k-i-1))
            pred=pred+(f(r)-f(r+1))*cross(a,y)[2]
    e=max(e,residual(D(q(f))-pred))
    E,U=np.linalg.eigh(H)
    for beta in (.15,1.,3.):
        weights=np.exp(-beta*(E-E.min()))
        rho=(U*weights)@U.conj().T/weights.sum()
        mean=lambda a:np.trace(rho@a)
        chi=mean(Z[0]@sum(Z)).real
        assert chi>=np.exp(-beta)/4-1e-11
        e=max(e,abs(mean(DP@Q)+mean(P@edge)))
        print(f'N={n} J={J:+} beta={beta:g} chi_end={chi:.9f} signed_overlap={J*mean(DP@Q).real/n:.9f}')
    assert e<2e-11
if __name__=='__main__':
    for n in (4,5,6,7):
        for J in (-1,1):test(n,J)
    print('open-chain algebra and thermal tests pass')
