"""Check relevant virtual hoppings and the sector-dependent dual map."""
import numpy as np
from scipy.integrate import quad
from scipy.special import gammaln

# t=1, U=1 in the second-order coefficients only.
for r in [2.,6.,10.]:
    k=np.arange(110)
    p=np.exp(-r+k*np.log(r)-gammaln(k+1))
    d=2*p/(1+k/r)
    a=d.sum()
    b=d@((-1.)**k)
    def integ(sign):
        return quad(lambda x:2*np.exp(-x-r*(1+sign*np.exp(-x/r))),
                    0,np.inf,epsabs=1e-14)[0]
    assert abs(a-integ(-1))<1e-11 and a>=1
    assert abs(b-integ(1))<1e-11 and 0<b<=2*np.exp(-r)
    print("U/w %.0f  a %.10f  b %.10f"%(r,a,b))

L=6
N=2**L
idx=np.arange(N)
X=[]
Z=[]
for j in range(L):
    X.append(np.eye(N)[idx^(1<<j)])
    Z.append(np.diag(1.-2*((idx>>j)&1)))
for sign in [1,-1]:
    U=np.zeros((N,N))
    for s in range(N):
        q=sum((((s>>j)^(s>>((j+1)%L)))&1)<<j for j in range(L))
        U[q,s]=(sign if s&1 else 1)/np.sqrt(2)
    P=U@U.T
    assert np.allclose(P,np.diag([int(k.bit_count()%2==0) for k in range(N)]))
    for j in range(L):
        assert np.allclose(U@X[j]@U.T,(sign if j==0 else 1)*X[j-1]@X[j]@P)
        assert np.allclose(U@Z[j]@Z[(j+1)%L]@U.T,Z[j]@P)
print("Both dual seams checked.")
for N in [6,8,10,12]:
    theta=np.pi/N
    assert 4*N*(1-np.cos(theta))<=2*np.pi**2/N
print("Distributed seam bound checked.")

# Explicit constants in the slab and form estimates. Work in logs where needed.
tau=2000.
gamma=np.log(2)/(2*tau)
eta=np.exp(-450.)
assert 8*np.exp(-30)<.25
logK=np.log(2.)
log_label=8*logK+tau*np.exp(-30)-np.log(np.exp(420.)-1)
log_free=logK-tau/4
assert max(log_label,log_free)<-400.
assert 9*logK-400/8<-40.
first=2*np.exp(-40)*2**19
assert 18**2*first<1 and first/(1-18**2*first)<.5
assert 8*np.log(2)/tau<1 and 576*eta/gamma<.25
assert 8*501*np.exp(-50)<1
ratio=2*np.exp(-50)+1e4*501**2*np.exp(-50)+4*200**2*501**3*np.exp(-100)
assert ratio<1
assert np.sqrt(3)/2-4*501*np.exp(-1000.)-64*501*np.exp(-500.)>.5
print("deletion series %.6g, gap constant %.6g, bounded-part ratio %.6g"%
      (first/(1-18**2*first),gamma,ratio))

# Independent spin-occupation matrix elements on a bond. Intermediate phonon
# levels are retained in the Poisson sum, without changing their signs by hand.
from itertools import product
from math import factorial
r=3.
states=list(product(range(2),repeat=4)) # site 1 up/down, site 2 up/down
low=[(1,1,0,0),(0,0,1,1)]
def coh(v,k):
    return np.exp(-v*v/2)*v**k/np.sqrt(float(factorial(k)))
for seam in [-1.,1.]:
    W=np.zeros((2,2))
    for u in states:
        if u[0]+u[1]!=1 or u[2]+u[3]!=1: continue
        for k,l in product(range(26),repeat=2):
            y=np.zeros(2)
            for j,x in enumerate(low):
                if x[0]+x[2]!=u[0]+u[2]: continue
                if x[1]+x[3]!=u[1]+u[3]: continue
                v=(x[0]+x[1]-1)*np.sqrt(r/2)
                y[j]=-seam*coh(v,k)*coh(-v,l)
            W-=np.outer(y,y)/(1+(k+l)/r)
    assert np.allclose(W,-np.array([[integ(-1),integ(1)],[integ(1),integ(-1)]]))
    print("seam %2.0f second order diagonal %.8f swap %.8f"%(seam,W[0,0],W[0,1]))

# Exact inclusion-exclusion for two consecutive overlapping local edge terms
# followed by cyclic time contraction on a three-qubit product vacuum.
from scipy.linalg import expm
X=np.array([[0.,1.],[1.,0.]])
I=np.eye(2)
H0=np.diag([i.bit_count() for i in range(8)])
V0=.17*np.kron(np.kron(X,X),I)
V1=.22*np.kron(I,np.kron(X,X))
F=expm(-H0)
T=expm(-H0-V0-V1)
C0=expm(-H0-V0)-F
C1=expm(-H0-V1)-F
C01=T-expm(-H0-V0)-expm(-H0-V1)+F
parts=[F,C0,C1,C01]
assert np.max(abs(sum(parts)-T))<1e-12
trace_val=sum(np.trace(parts[i]@parts[j]@parts[k]@parts[l])
              for i,j,k,l in product(range(4),repeat=4))
assert abs(trace_val-np.trace(np.linalg.matrix_power(T,4)))<1e-11
print("Two-label time-slab trace %.10f"%trace_val)
