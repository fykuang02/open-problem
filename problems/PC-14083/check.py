"""Finite-time duality and an independent modular dimension check."""
from itertools import product
from functools import reduce
from math import gcd
import numpy as np

def ring(t):
    words=list(product([0,1],repeat=t))
    def orbit(a):
        return {b[j:]+b[:j] for b in (a,a[::-1]) for j in range(t)}
    labels=sorted({min(orbit(a)) for a in words})
    d=len(labels)
    assert d==(sum(2**gcd(t,j) for j in range(t))+t*(2**((t+1)//2)))//(2*t)
    idx={a:j for j,b in enumerate(labels) for a in orbit(b)}
    M=[np.zeros((d,d),dtype=np.int64) for _ in range(2)]
    for i,w in enumerate(labels):
        for j in range(t):
            u=w[:j]+(1-w[j],)+w[j+1:]
            M[w[j]][i,idx[u]]+=1
    D=np.array([(-1)**(sum(w[j]!=w[j-1] for j in range(t))//2) for w in labels])
    gen=M+[D[:,None]*x*D for x in M]
    basis={}
    queue=[]
    p=101
    def insert(x):
        x=x.ravel()%p
        while x.any():
            a=x.nonzero()[0][0]
            if a not in basis:
                x=(x*pow(int(x[a]),-1,p))%p
                basis[a]=x
                queue.append(x.reshape(d,d))
                return
            x=(x-x[a]*basis[a])%p
    for g in gen:insert(g)
    while queue:
        x=queue.pop()
        for g in gen:insert(x@g-g@x)
    assert len(basis)==d*(d+1)//2
    print('odd t',t,'bracelets',d,'Lie rank modulo 101',len(basis),'M2 %.8f'%(2**t/d))

def paulis(m):
    bits=np.arange(2**m)
    return np.array([1.-2*((bits>>i)&1) for i in range(m)])

def rotations(sign,n):
    u=np.array([[1.,sign*1j],[sign*1j,1.]])/np.sqrt(2)
    return reduce(np.kron,[u]*n)

def dual(t):
    h=np.array([.29,-.31,.84,.71])
    L=len(h)
    z=paulis(L)
    A=rotations(-1,L)*np.exp(-1j*(np.pi/4*(z[:-1]*z[1:]).sum(axis=0)+h@z))
    v=np.ones(2**t)/np.sqrt(2**t)
    z=paulis(t)
    C=rotations(1,t)
    U=C*np.exp(.25j*np.pi*(z*np.roll(z,1,axis=0)).sum(axis=0))
    w=v.copy()
    for x in h:w=U@(np.exp(-1j*x*z.sum(axis=0))*w)
    assert abs(abs(np.trace(np.linalg.matrix_power(A,t)))-2**(t/2)*abs(v@w))<1.e-10
    B=z[0]*0.
    for i in range(t):B+=z[i]
    W=np.linalg.matrix_power(U,(t+1)//2)
    Y=np.array([[0.,-1j],[1j,0.]])
    Z=np.diag([1.,-1.])
    S=[Y if i%2==0 else Z for i in range(t)]
    target=sum(reduce(np.kron,S[i:]+S[:i]) for i in range(t))
    assert np.allclose(W@np.diag(B)@W.conj().T,target)
for t in (3,5,7):
    ring(t)
    dual(t)
print('open-chain trace moduli and full-length alternating words passed')
