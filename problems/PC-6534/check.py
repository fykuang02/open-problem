"""Small noncommuting checks. Run with NumPy and SciPy."""
from itertools import product
import numpy as np
from scipy.linalg import eigh,expm
X=np.array([[0.,1.],[1.,0.]])
Z=np.diag([1.,-1.])
I=np.eye(2)
def spin(L,i,A):
    return np.kron(np.identity(2**i),np.kron(A,np.identity(2**(L-i-1))))
def chain(h):
    L=len(h)
    zz=[spin(L,i,Z) for i in range(L)]
    xx=[spin(L,i,X) for i in range(L)]
    return sum(v*z+.47*x for v,z,x in zip(h,zz,xx))+sum(a@b for a,b in zip(zz,zz[1:]))
def trprod(x,y):
    return np.einsum('ij,ji->',x,y)
beta=.18
def p(h):
    return np.exp(-beta*np.linalg.eigvalsh(chain(h))).mean()
for n in (2,3,4,5,6):
    av=sum(1/p(v) for v in product([-1.,2.],repeat=n))/2**n
    print(n,"annealed cost per site","%.8f"%(-np.log(av)/n))
a,b=chain([1.,2.,-1.]),chain([1.,-1.,2.])
d=np.kron(a,np.eye(8))+np.kron(np.eye(8),b)
h=chain([1.,2.,-1.,1.,-1.,2.])
x,y=eigh(h);u,v=eigh(a);z,w=eigh(b)
q=np.kron(v,w)
diff=x[:,None]-(u[:,None]+z[None,:]).ravel()
overlap=(y.T@q)**2
for sign in (-1,1):
    moments=(overlap*np.exp(sign*beta*diff)).sum(axis=0)
    ratio=expm(sign*.5*beta*h)@expm(-sign*.5*beta*d)
    assert np.allclose(moments,((ratio@q)**2).sum(axis=0))
    assert max(moments)<=np.linalg.norm(ratio,2)**2+1.e-12
threshold=1.7
Q=np.kron(v[:,abs(u)<threshold]@v[:,abs(u)<threshold].T,np.eye(8))
mask=np.repeat(abs(u)<threshold,8)
on=abs(x-.17)<1.4
actual=trprod(Q,y[:,on]@y[:,on].T)
assert np.isclose(actual,overlap[on,:][:,mask].sum())
assert np.linalg.norm(Q@h-h@Q)>1.e-6
print("shell-block overlap","%.9f"%actual)
print("PASS. Finite identities only.")
