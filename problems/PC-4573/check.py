"""Algebraic checks of the kernel, orbit weights, field scaling and projection."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from math import exp,sin,cos,sqrt,pi
from itertools import product
import numpy as np

def pol(n):
    a=sqrt((1+n[2])/2)
    b=complex(n[0],n[1])/(2*a)
    return np.array([[a,b],[-np.conj(b),a]])
def kernel(x,s):
    return ((1+x)/2)**int(8*s)+((1-x)/2)**int(8*s)+2*((1-x*x)/4)**int(4*s)
pattern=np.array([0,0,1,1]*2)
def trans(n,m,s):
    a,b=pol(n)[pattern],pol(m)[pattern]
    return sum(np.prod(np.sum(a.conj()*np.roll(b,k,axis=0),axis=1))**int(2*s) for k in range(4))
ns=[np.array(x)/np.linalg.norm(x) for x in [(1,3,2),(-1,0,4),(0.,1.,0.),(6,0,1)]]
slist=(.5,1.,1.5,2.,4.,9.)
for n,m,s in product(ns,ns,slist):
    assert abs(trans(n,m,s)-kernel(n@m,s))<2.e-12
print('Product-spinor kernel checks:',len(ns)**2*len(slist))

# Explicit D8 average and spin-1/2 field and interaction on the whole ring.
L=8
dim=1<<L
def is_state(n):
    v=np.array([1.])
    for w in pol(n)[pattern]:
        v=np.kron(v,w)
    return v
def sym(v):
    a=v.reshape([2]*L)
    return sum(a.transpose(np.roll(order,k)).ravel()
               for k in range(L) for order in [np.arange(L),np.arange(L)[::-1]])/(2*L)
z=np.array([[(1-2*((i>>(7-j))&1))/2 for j in range(8)] for i in range(dim)])
V=-3.6*(z*np.roll(z,1,axis=1)).sum(axis=1)
def field(v):
    return .4*z.sum(axis=1)*v+1.2*sum(v[np.arange(dim)^(1<<j)] for j in range(8))
P=np.array([sym(v) for v in np.eye(dim)])
assert np.allclose(P@P,P) and np.allclose(P,P.T)
for n in ns:
    u=is_state(n)
    w=2*sym(u)
    assert abs(w.conj()@w-1)<1.e-12
    assert np.linalg.norm(V*u)<7.2+1.e-12
    var=2*(2.4**2+.4**2-(n@np.array([2.4,0.,.4]))**2)
    assert abs(np.linalg.norm(field(u))**2-var)<1.e-12
    assert abs(w.conj()@(field(w)+V*w))<1.e-12
    for m in ns:
        assert abs(w.conj()@(2*sym(is_state(m)))-kernel(n@m,.5))<1.e-12
print("Spin 1/2 invariant-sector dimension:",round(P.trace()))
print("Eight-spin field variance, normalization and interaction bounds verified.")

# Scaled field characteristic function, with a shrinking tilt.
for k in (10,100,1000,10000):
    s=k*k
    a=s**(-.25)
    v=2*sqrt(s)*a
    y=(1-a*a*sin(1/(2*v))**2)**(8*s)
    print(f"s={s}  scaled dispersion={v:.6f}  field characteristic at 1={y:.6f}")
print(f"Gaussian target={exp(-.5):.6f}")
print(f"lower bound on liminf(mean scarness / log s)={10*exp(-.5)/sqrt(2*pi):.8f}")
