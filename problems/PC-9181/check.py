"""Finite Fourier-path, rank-affinity and nested geometry checks. NumPy."""
import numpy as np
from itertools import product


def test_path(q,h):
    z=np.exp(2j*np.pi/q)
    x=np.arange(q)
    F=z**np.outer(x,x)/np.sqrt(q)
    # Directly project a graph state on prescribed Fourier outcomes.
    for obs in product(range(q),repeat=h-1):
        C=np.zeros((q,q),dtype=complex)
        for mid in product(range(q),repeat=h-1):
            phase=sum(i*j for i,j in zip(mid,obs))+sum(i*j for i,j in zip(mid,mid[1:]))
            C+=z**(phase+x[:,None]*mid[0]+x[None,:]*mid[-1])/q**h
        T=F.copy()
        for s in obs:
            T=(T*z**(s*x))@F
        assert np.max(np.abs(C*q**(h/2)-T))<1.e-11
        if h%2:
            T=F@T
        assert np.max(np.abs(np.abs(T)-np.round(np.abs(T))))<1.e-11
        assert np.max(abs(T@T.conj().T-np.eye(q)))<1.e-11
    return q**(h-1)


print('path outcomes',sum(test_path(q,h) for q,h in product((2,3,4),(2,3,4))))


def nested(r):
    # Horizontal edges at each row. Vertical edges between rows y,y+1
    # on columns x of parity y. Use a zigzag in each vertical strip.
    used=set()
    for i in range(1,r+1):
        a=-4*i
        y0=1-4*i
        y1=4*i
        w=[(x,y0) for x in range(1,a,-1)]
        for y in range(y0,y1):
            xx=a+(y%2)
            if w[-1]!=(xx,y):
                w.append((xx,y))
            w.append((xx,y+1))
        w.extend((x,y1) for x in range(w[-1][0]+1,2))
        assert len(w)==len(set(w)) and not used.intersection(w)
        assert w[0][0]==w[-1][0]==1 and all(x<=0 for x,y in w[1:-1])
        for (x,y),(u,v) in zip(w,w[1:]):
            assert abs(x-u)+abs(y-v)==1 and (v==y or x%2==min(y,v)%2)
        used.update(w)


for r in range(1,35):
    nested(r)
print('disjoint staggered brickwork paths tested through r=34')
rng=np.random.default_rng(17)
for m in (3,8,13):
    for D in range(1,m+1):
        u,v=[np.linalg.qr(rng.normal(size=(2*m,D))+1j*rng.normal(size=(2*m,D)))[0] for _ in range(2)]
        s=rng.random(D)
        psi=((u*(s/np.linalg.norm(s)))@v.T).reshape((m,2,m,2))
        p=(abs(psi)**2).sum(axis=(1,3))
        affinity=sum(np.sqrt(p[np.arange(m),rng.permutation(m)]/m))
        assert affinity<=np.sqrt(D/m)+1.e-12
        ref=np.zeros((m,m))
        ref[np.arange(D),np.arange(D)]=1/D
        assert abs(sum(np.sqrt(np.diag(ref)/m))-np.sqrt(D/m))<1.e-12
print('24 rank-affinity tests and saturating examples checked')
