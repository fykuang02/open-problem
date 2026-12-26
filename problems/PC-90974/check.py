"""Check the compression and the rotated-basis bound on complex polynomials."""
from fractions import Fraction as F
from math import comb, sqrt
import numpy as np

t = F(6,5)
D = (1+1/t)**2*(1+t+t*t/2)
assert D == F(8833,900) and D < F(1769973,10**6)**4
print('fourth power', D, 'bound %.10f'%float(D)**.25)
for m in (4,8,12,24,64,128):
    h = m//2
    eigenvalues = []
    for d in range(m+1):
        raw = sum((-1)**k*comb(d,k)*comb(m-d,h-k) for k in range(h+1))
        val = F(raw,comb(m,h))
        expected = 0 if d%2 else F((-1)**(d//2)*comb(h,d//2),comb(m,d))
        assert val == expected and val+F(1,m-1) >= int(d==0)
        eigenvalues.append(val)
    assert min(eigenvalues) == -F(1,m-1)
    print('slots per orbital',m,'minimum averaged swap',min(eigenvalues))
rng = np.random.default_rng(90974)

def basis(s,n):
    a = [1.]
    for j in range(1,n):
        a.append(a[-1]*(j-1+s)/j)
    return np.array(a)

def test(C):
    n = len(C)
    a, b = basis(.25,n), basis(.5,n)
    assert np.allclose(np.convolve(a,a)[:n],b)
    def lift(y):
        return np.array([[y[i+j]*sqrt(a[i]*a[j]/b[i+j]) if i+j<n else 0
                          for j in range(n)] for i in range(n)])
    f,g = map(lift,C.T)
    Q = f@f.conj().T+g@g.conj().T
    ev,vec = np.linalg.eigh(Q)
    u = vec[:,-1]
    overlap = np.array([np.vdot(u,x@u.conj()) for x in [f,g]])
    U = np.linalg.qr(overlap.conj()[:,None],mode='complete')[0]
    y,z = (C@U).T
    f,g = lift(y),lift(z)
    Qf,Qg = f@f.conj().T,g@g.conj().T
    assert np.allclose(Qf+Qg,Q,rtol=0,atol=1e-11)
    assert abs(np.vdot(u,g@u.conj()))<1e-11
    x = max(0,ev[-1]-1)
    assert x<=.5+1e-11
    y,z = y*np.sqrt(b),z*np.sqrt(b)
    product = lambda a,b: np.linalg.norm(np.convolve(a,b))**2
    A,B,AB = product(y,y),product(z,z),product(y,z)
    assert AB <= np.vdot(Qf,Qg).real+1e-11
    assert A <= np.vdot(Qf,Qf).real+1e-11
    assert B <= np.vdot(Qg,Qg).real+1e-11
    assert A+2*AB+B <= np.sum(ev**2)+1e-11
    assert B <= 1-2*x*x+1e-11 and AB <= .5+1e-11
    assert A+2*float(t)*AB+float(t)**2*B <= float(1+t+t*t/2)+1e-11

for n in [3,7,16]:
    test(np.eye(n,2,dtype=complex))
    for _ in range(32):
        C = rng.normal(size=(n,2))+1j*rng.normal(size=(n,2))
        test(np.linalg.qr(C)[0])
    print('dimension',n,'33 subspaces checked')
