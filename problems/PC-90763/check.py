"""Finite checks for the small-gap reduction."""
import numpy as np
from itertools import combinations
from functools import reduce
X=np.array([[0.,1.],[1.,0.]])
Z=np.diag([1.,-1.])
Y=1j*X@Z
def at(A,j,n=4): return np.kron(np.eye(2**j),np.kron(A,np.eye(2**(n-j-1))))
def kron(xs):return reduce(np.kron,xs)
x,y,z=[[at(a,i) for i in range(4)] for a in (X,Y,Z)]
t=np.eye(16)
w=np.column_stack([t[:,0]+t[:,15],t[:,5]+t[:,10]])/np.sqrt(2)
v=kron([(X+Z)/np.sqrt(2)]*4)@w
vs=x+y+z+[a@b for a,b in zip(z,z[1:])]
def defect(U,a):
    q=U.conj().T@a@U
    return np.linalg.norm(q-.5*np.trace(q)*np.eye(2),2)
assert max(defect(v,a) for a in vs)<1e-13
print("Four-qubit code passes every compression test.")
rng=np.random.default_rng(127)
vec=rng.normal(size=16)+1j*rng.normal(size=16)
vec/=np.linalg.norm(vec)
total=0
for j in range(5):
    for S in combinations(range(4),j):
        B=vec.reshape([2]*4).transpose(list(S)+[i for i in range(4) if i not in S]).reshape(2**j,-1)
        rho=B@B.conj().T
        total+=(-1)**j*np.sum(abs(rho)**2)
assert abs(total-abs(vec.T@kron([Y]*4)@vec)**2)<1e-13
print("Spin flip and alternating purity sum agree.")
g=.37
fields=rng.uniform(-1,1,4)
gam=rng.uniform(-1,1,4)
J=rng.uniform(-1,1,5)
H=sum(h*a+g*r*b for h,r,a,b in zip(fields,gam,z,x))+J[0]*z[0]+J[-1]*z[-1]
H+=sum(c*a@b for a,b,c in zip(z,z[1:],J[1:]))
e,U=np.linalg.eigh(H)
for i in range(4):
    assert np.linalg.norm(H@z[i]-z[i]@H+2j*g*gam[i]*y[i])<1e-13
for a in [z[1],g*x[0],z[1]@z[2]]:
    V=U.T@a@U
    h=2.e-5
    ep,em=[np.linalg.eigvalsh(H+s*h*a) for s in (-1,1)]
    assert np.max(abs((em-ep)/(2*h)-np.diag(V)))<1.e-6
    numeric=-np.cumsum(ep+em-2*e)[:-1]/h**2
    exact=np.array([2*np.sum(V[:k,k:]**2/(e[None,k:]-e[:k,None])) for k in range(1,16)])
    assert np.all(exact>=0) and np.allclose(numeric,exact,rtol=3.e-4,atol=2.e-4)
    print("Sum of cut curvatures",format(sum(exact),".6f"))
print("Slopes, cut curvature and the missing Y direction verified.")
