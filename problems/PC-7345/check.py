from itertools import product
import numpy as np
rng=np.random.default_rng(7345)
def gate():
    a,r=np.linalg.qr(rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)))
    return a*(np.diag(r)/np.abs(np.diag(r)))
n=6
j=6
d=2*j+1
g={(t,i):gate() for t in range(d) for i in range(t%2,n-1,2)}
Z=np.diag([1.,-1.])
B=np.kron(Z,np.eye(2**(n-1)))
M=np.kron(np.eye(2**(n-1)),Z)
def otoc(r,s,short):
    b=B.copy()
    for t in range(2*r if short else 0,d-2*s if short else d):
        for i in range(t%2,n-1,2):
            if i==0 and t<2*r or i==n-2 and t>=d-2*s:continue
            v=np.kron(np.kron(np.eye(2**i),g[t,i]),np.eye(2**(n-2-i)))
            b=v@b@v.conj().T
    return np.array([np.trace(np.linalg.matrix_power(b@M,2*k))/2**n for k in (2,3,4)])
err=0.
for r in range(j+1):
    for s in range(j+1-r):
        err=max(err,np.max(abs(otoc(r,s,False)-otoc(r,s,True))))
assert err<1e-10
print("28 deletions at orders 2,3,4 agree within 1e-10")
for r,s in product(range(1,5),repeat=2):
    for b in product([0,1],repeat=r+s):
        c=sum((-1)**(x+y) for x,y in product((0,1),repeat=2)
              if not (x and b[r-1]) and not (y and b[-1]))
        assert c==b[r-1]*b[-1]
print("mixed-difference subset test passed")
for m in range(1,101):
    y=np.r_[1.,1.,rng.uniform(-1,1,m-1),.5]
    a=np.diff(y,n=2)
    assert max(abs(a))>=1/(m*(m+1))-1e-12
    assert a@a>=.25/sum(i*i for i in range(1,m+1))-1e-12
print("100 discrete curvature tests passed")
