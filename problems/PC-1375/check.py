"""Explicit bounded examples. Integer calculations over the prime field."""
import numpy as np
p=1000003
def kron(*q):
    z=np.eye(1,dtype=np.int64)
    for a in q:z=np.kron(z,a)
    return z
I=np.eye(2,dtype=np.int64)
Z=np.diag([1,-1])
C=Z+np.array([[0,1],[1,0]])
def unit(n):return np.eye(2**n,dtype=np.int64)
def op(A,n,j):return kron(unit(j),A,unit(n-1-j))
def insert(r,B):
    r=r.copy()%p
    for j,u in B.items():r=(r-u*r[j])%p
    nz=np.flatnonzero(r)
    if len(nz):
        j=int(nz[0])
        B[j]=r*pow(int(r[j]),p-2,p)%p
def test(n):
    # Physical order: outer left through center through outer right.
    L=2*n;D=2**L
    H=np.zeros((D,D),dtype=np.int64)
    for j in range(n):
        a=[7,11,19,29][j]
        b=[3,5,13,17][j]
        H+=a*(op(Z,L,j)-op(Z,L,L-j-1))
        if j:
            H+=b*(op(C,L,j-1)@op(C,L,j)-op(C,L,L-j-1)@op(C,L,L-j))
    phi=np.array([1,0,0,1])
    H+=kron(unit(n-1),2*unit(2)-np.outer(phi,phi),unit(n-1))
    v=np.array([int(format(x,'0%db'%L)==format(x,'0%db'%L)[::-1]) for x in range(D)])
    assert not np.any(H@v)
    A={};B={};E={}
    y=op(C,L,0)@v
    for r in range(D):
        for w in y.reshape(2,-1):insert(w,A)
        for w in y.reshape(-1,2).T:insert(w,B)
        y=H@y%p
        if len(A)==len(B)==D//2:break
    for w in H:insert(w,E)
    assert len(E)==D-1 and len(A)==len(B)==D//2
    print('L',L,'rank H',len(E),'prefix/suffix ranks',len(B),len(A),'last power',r)
for n in (1,2,3,4):test(n)
