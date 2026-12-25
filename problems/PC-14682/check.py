"""Analytic-constant check, local decomposition and quadrature on a one-design."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from functools import reduce
from itertools import product
from fractions import Fraction as F
def moment(m):
    val=s=F(1,2*m+1)
    for i in range(1,m+1):
        val*=F(2*(m-i+1),2*(m-i+1)-1)*F(2*i-1,2*i+1)
        s+=val
    return s

assert moment(1)==F(5,9)
N=256
l=sum(F(1,i*2**i) for i in range(1,N+1))
M=sum(moment(i)/(2*i*(2*i-1)) for i in range(1,N+1))
J=l-M-moment(N+1)/(2*N)
v=l-1+2*J
assert v>F(41175,100000)
print('N',N,'lower estimate of integral',round(float(J),10),'velocity lower estimate',round(float(v),10))
I=np.eye(2)
X=I[::-1]
Z=np.diag([1.,-1.])
def kron(*args):return reduce(np.kron,args)
def local(A,j,n):return kron(np.eye(1<<j),A,np.eye(1<<(n-j-1)))
def floquet(h):
    n=len(h)
    z=[local(Z,j,n).diagonal() for j in range(n)]
    d=np.exp(-1j*(sum(t*a for t,a in zip(h,z))+np.pi/4*sum(a*b for a,b in zip(z,z[1:]))))
    return kron(*([(I-1j*X)/np.sqrt(2)]*n))*d[None,:]

def histories(h,spin):
    n=len(h)
    U=floquet(h)
    E=local(Z,0,n)
    V=kron(*spin).reshape(-1,1)
    for j in range(n):
        A=local(X,j,n)
        assert np.linalg.norm(E@A+A@E)<1.e-10
        if j>0:
            B=local(Z,j-1,n)
            assert np.linalg.norm(E@B+B@E)<1.e-10
        V=np.hstack((V,E@V))
        E=U.conj().T@E@U
    return V

def entropy(v):
    x=np.linalg.svd(v,compute_uv=False)**2
    return -np.sum(x*np.log(np.maximum(x,1.e-100)))
def hbin(r):
    a=(1+np.array([r,-r]))/2
    return -np.sum(a*np.log(np.maximum(a,1.e-100)))
def spin(t,p):return np.array([np.cos(t/2),np.exp(1j*p)*np.sin(t/2)])
def sig(n):return np.asarray([(-1j)**k.bit_count() for k in range(1<<n)])
for n in range(1,6):
    l=[.31*x-.97 for x in range(n)]
    r=[.1+.33*x for x in range(n)]
    a=[spin(.3+.61*x,.23+.51*x) for x in range(n)]
    b=[spin(1.56-.19*x,.21*x) for x in range(n)]
    V=histories(l,a)
    W=histories(r,b)
    z=[np.vdot(v,Z@v).real for v in a]
    low=hbin(z[0])+sum(np.log(2)-hbin(x)+hbin(np.sqrt(x*x+y*y-x*x*y*y)) for x,y in zip(z,z[1:]))
    assert low<=entropy(V/2**(n/2))+1.e-10
    diag=np.diag(sig(n))
    history=entropy(V@diag@W.T/2**(n/2))
    U=floquet(l[::-1]+r)
    q=kron(*(a[::-1]+b))
    for _ in range(n):q=U@q
    direct=entropy(q.reshape(1<<n,1<<n))
    assert abs(direct-history)<1.e-10
    print('kicks',n,'history and direct entropy',round(history,7),'left history entropy',round(entropy(V/2**(n/2)),7))

n=3
p=spin(.91,.4)
q=np.array([-p[1].conjugate(),p[0].conjugate()])
V=[histories([.37,-.45,.67],u) for u in product((p,q),repeat=n)]
assert np.linalg.norm(sum(A.conj().T@A for A in V)/len(V)-np.eye(1<<n))<1.e-10
right=np.mean([entropy(A/2**(n/2)) for A in V])
both=np.mean([entropy((A*sig(n))@B.T/2**(n/2)) for A in V for B in V])
assert 2*right-n*np.log(2)<=both<=right
print('one-design lower, mean, upper',*(round(y,7) for y in (2*right-n*np.log(2),both,right)))
