"""Finite tests for the exponential estimate. The matrix test uses the exact Hermitian part."""
from math import comb,exp,expm1,log1p,sqrt
import numpy as np

def transfer(n,q):
    j=(n+q)//2
    value=lambda k:sqrt(comb(k,q)*comb(n-k+q,q))/comb(n,q)
    if n<25:
        assert abs(value(j)-max(value(k) for k in range(q,n+1)))<1e-12
    return value(j)

for n in range(1,25):
    for q in range(1,n+1):
        assert transfer(n,q)<=1+1e-12

# A finite matrix illustration of the semigroup argument, with site-dependent hopping.
h=np.diag([2.,1.,3.,.5,2.])
hop=np.diag([-.3,-1.,-.6,-.9],1)
h=h+hop+hop.T
E,V=np.linalg.eigh(h)
def heat(t):
    return (V*np.exp(-t*E))@V.T

for s in (.05,.4,.85,1.4):
    d=np.exp(-s*np.array([1.,.8,.2,.0,.0]))
    conjugate=lambda M:d[:,None]*M/d[None,:]
    gen=conjugate(h)
    vals=np.linalg.eigvalsh((gen+gen.T)/2)
    U=np.zeros_like(h)
    U[0,4]=1
    for t in (.1,.3,1.):
        D=conjugate(heat(t))
        assert np.allclose(conjugate(U),exp(-s)*U)
        assert abs(np.trace(U@heat(t))-exp(-s)*np.trace(U@D))<1.e-12
        sv=np.linalg.svd(D,compute_uv=False)
        residual=np.cumsum(np.log(sv)+t*vals)
        assert np.max(residual)<1.e-10
        assert sum(sv)<=np.exp(-t*vals).sum()+1.e-10
        assert abs(np.trace(U@heat(t)))<=exp(-s)*sum(sv)+1.e-10
print("prefactors and singular values passed")

N=80000
T=50.
b=1.054571817e-34**2/(166*1.66053906660e-27*1.380649e-23*T*1.e-9)*1.e12
depth=b*6**2/(2*3**2)
K=transfer(N,1)*exp(-6+20*depth)
print("b_T in square micrometres",b)
print("length-only factor",exp(-8.4**2/(2*N*b)))
print("depth/kB in nK",T*depth)
print("K1 bound and normalized orbital bound at modified mean 20",K,K/.2)
assert K<.01284 and K/.2<.0642
print("original total count Binomial(N,0.0001), illustrative K1 bound",
      transfer(N,1)*exp(-6+N*log1p(.0001*expm1(depth))))
