"""Small exact-network checks of the half-algebra estimates and scalar arithmetic."""
import numpy as np
from math import comb, log, exp
rng=np.random.default_rng(11799)
def unit(n):
    q,r=np.linalg.qr(rng.standard_normal((n,n))+1j*rng.standard_normal((n,n)))
    p=np.diag(r)
    return q*(p/np.abs(p))
def dep(A,k,N):
    a,b=2**k,2**(N-k)
    return np.kron(np.trace(A.reshape(a,b,a,b),axis1=1,axis2=3)/b,np.eye(b))
norm=lambda x: np.linalg.norm(x,2)
comm=lambda a,b: norm(a@b-b@a)/2
def test():
    # Arbitrary contractions on a prefix and suffix, transported by two random layers.
    N=5
    U=np.kron(np.kron(unit(4),unit(4)),np.eye(2))
    V=np.kron(np.eye(2),np.kron(unit(4),unit(4)))
    A=U.conj().T@np.kron(unit(2),np.eye(16))@U
    B=V@np.kron(np.eye(4),unit(8))@V.conj().T
    assert norm(dep(A,2,N)-A)<1e-12
    for k in (0,1,2):
        core=dep(A,k,N)
        tail=A-core
        assert norm(core)<1+1e-12
        assert comm(A,B)<=comm(core,B)+comm(tail,B)+1e-12
        assert norm(dep(tail,2,N)-tail)<1e-12
    shells=[dep(A,i+1,N)-dep(A,i,N) for i in range(2)]
    assert comm(A,B)<=sum(comm(s,B) for s in shells)+1e-12
    for i,S in enumerate(shells):
        assert norm(S)<=norm(A-dep(A,i,N))+1e-12
for _ in range(40):test()
print('40 two-layer truncation and shell tests passed')
for u in (.7,.8,.9,.95):
    theta=(u-.6)/.4
    h=.5*theta*(1-theta)**((1-theta)/theta)
    k=150
    tail=sum(comb(k,j)*h**j for j in range(k+1) if j>=theta*k)
    assert tail<exp(-k*theta*log(2))*(1+1e-9)
    print('v=0.6, u=%.2f, half threshold=%.9f'%(u,h))
