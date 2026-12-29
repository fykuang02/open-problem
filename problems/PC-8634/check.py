import numpy as np
from threadpoolctl import threadpool_limits

def chain(g,p,v,n=84):
    H=v*np.eye(n)+np.diag(np.ones(n-1),1)+np.diag(np.ones(n-1),-1)
    H[0,0]+=p
    H[0,1]=H[1,0]=g
    return H

def poles(g,p,v):
    m=g*g-1
    r=(-p+np.array([-1.,1.])*np.sqrt(p*p+4*m))/(2*m)
    E=v+p+g*g*r
    D=1/np.sqrt(1+g*g*r*r/(1-r*r))
    return E,D

def matrices(g,p,v):
    H=chain(g,p,v)
    n=len(H)
    D=np.diag(np.r_[1.,np.zeros(n-1)])
    Q=np.diag(np.r_[1.,1.,np.zeros(n-2)])
    E,Z=np.linalg.eigh(H)
    edges,amp=poles(g,p,v)
    pair=Z[:,[0,-1]]
    pair=pair*np.sign(pair[0])
    assert max(abs(edges-E[[0,-1]]))<1.e-12
    assert max(abs(amp-pair[0]))<1.e-11
    values,waves=np.linalg.eigh(H-v*(np.eye(n)-Q))
    R=(waves*(1/(1+np.exp(values))))@waves.T
    coherence=pair[:,0]@R@pair[:,1]
    assert abs(coherence)>1.e-5
    W=pair[:,1]@D@pair[:,0]
    derivative=pair[:,1]@(D@(H@D-D@H)-(H@D-D@H)@D)@pair[:,0]
    assert abs(derivative-(2*(v+p)-edges.sum())*W)<1.e-12
    assert abs(pair[:,1]@Q@pair[:,0])>1.e-3
    return W*coherence,derivative*coherence

def annih(n,j):
    A=np.zeros((2**n,2**n))
    for k in range(2**n):
        if (k>>j)&1:
            A[k-(1<<j),k]=(-1)**((k%(1<<j)).bit_count())
    return A

with threadpool_limits(limits=1):
    w,_=matrices(2.,0.,.03)
    _,d=matrices(np.sqrt(5),.05,.06)
    k=np.exp(.19j)-1
    print("absolute summed-gap derivative on truncated arms","%.6e"%abs(w*d*abs(k)**2))
    assert abs(w*d)>1.e-10
    a,b,c,e=[annih(4,j) for j in range(4)]
    a1=.6j*a+.8*b
    c1=.8*c+.6j*e
    n0=c.T@c
    n1=c1.conj().T@c1
    u0=np.eye(16)+k*n0
    u1=np.eye(16)+k*n1
    lhs=(a1@u1)@(u0.conj().T@a.T)+(u0.conj().T@a.T)@(a1@u1)
    rhs=.6j*(u1@u0.conj().T)+abs(k)**2*(a.T@a1)@(n0@n1-n1@n0)
    assert np.max(abs(lhs-rhs))<1.e-12
    print("four-mode CAR identity, pole amplitudes and commutator derivative passed")
