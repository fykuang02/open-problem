"""Finite checks of the deterministic comparison, compression and averaging."""
import numpy as np
rng=np.random.default_rng(12327)

def adj(x):
    return x.conj().T

def root(x):
    a,b=np.linalg.eigh(x)
    assert a.min()>-1e-9
    return (b*np.sqrt(np.maximum(a,0)))@adj(b)

def random_matrix(n):
    z=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    return (z+adj(z))/(2*np.sqrt(n))

def comparison():
    n=13
    x,U=np.linalg.eigh(random_matrix(n))
    def sqrt_t(u,h):
        return (U*(1+((x-u)/h)**2)**(-.5))@adj(U)
    w=.14
    A=sqrt_t(0,w)
    G=8*w*w*np.eye(n,dtype=complex)
    B=np.zeros_like(G)
    for u in np.linspace(-1.,1.,51):
        v=rng.normal(size=n)+1j*rng.normal(size=n)
        v=v/np.linalg.norm(v)
        T=sqrt_t(u,.04)
        bad=np.outer(T@v,(T@v).conj())
        wt=8/(1+(u/w)**2)
        G+=wt*(T@T-bad)
        B+=wt*bad
    assert np.linalg.eigvalsh(G+B-A@A).min()>-1e-10
    sg,sb=root(G),root(B)
    Z=np.linalg.solve(G+B,A)
    U_,Y=sg@Z,sb@Z
    assert np.allclose(sg@U_+sb@Y,A)
    assert np.linalg.norm(np.vstack((U_,Y)),2)<=1+1e-10
    Q=adj(Y)@B@Y
    assert np.trace(Q).real<=np.trace(B).real+1e-10
    for k in (1,3,7):
        sel=rng.choice(n,k,replace=False)
        X=A[sel,:]
        upper=2*k*np.diag(G).real.max()*np.eye(n)+2*Q
        assert np.linalg.eigvalsh(upper-adj(X)@X).min()>-1e-9

def averaging(k):
    n=12
    H=random_matrix(n)
    z=.18+.74j
    B=H[k:,:k]
    eye=np.eye(k)
    C=z*eye-H[:k,:k]+adj(B)@np.linalg.solve(H[k:,k:]-z*np.eye(n-k),B)
    # Infinite integration by s = tan(t) and the midpoint rule.
    t=np.pi*((np.arange(256)+.5)/256-.5)
    resolvents=np.linalg.inv(np.tan(t)[:,None,None]*eye-C)
    A=(np.pi/256)*(resolvents/np.cos(t)[:,None,None]**2).sum(axis=0)
    assert np.allclose((A-adj(A))/(2j),np.pi*eye,rtol=1e-9,atol=1e-9)

for _ in range(16):
    comparison()
    for k in (1,3,8):
        averaging(k)
print("16 complex factorizations, 48 restricted norm bounds and 48 averaged resolvents passed")
for eps in np.arange(1,17)/1000:
    delta=eps/100
    widening=1/6+eps-2*delta/3
    assert widening-1/3+5*delta+1/6-3*eps < -eps
    assert widening-1+2*delta+.5+eps/2 < -1/3+2*eps
    assert -2*eps+2*delta < -eps
print("16 exponent choices checked")
