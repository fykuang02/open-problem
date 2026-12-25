"""Compare the physical half-chain propagation with a folded polynomial recurrence."""
import numpy as np
def direct(L):
    def layer(p):
        w=np.zeros((2*L,2*L),dtype=int)
        for j in range(L):
            k=j+1 if j%2==p else j-1
            if k<0 or k>=L:k=j
            w[j,j]=w[k+L,j]=w[k,j+L]=1
        return w
    return layer(1)@layer(0)%2

def apply(q):
    x,y=q
    return np.array([x+np.roll(x,1)+np.roll(y,-1), x+np.roll(y,-1)])%2

def fold(A,L):
    R=np.zeros((2,L,A.shape[1]),dtype=int)
    for j in range(L):
        if j%2==0:
            R[0,j//2]=A[j];R[1,-j//2]=A[L+j]
        else:
            R[0,-(j+1)//2]=A[j];R[1,(j+1)//2]=A[L+j]
    return R

def test(L):
    M=direct(L)
    assert np.array_equal(fold(M,L),np.stack([apply(q) for q in fold(np.eye(2*L,dtype=int),L).transpose(2,0,1)],axis=-1))
    v=np.eye(2*L,dtype=int)[:,[0,L]]
    V=np.c_[v,v[:,0]+v[:,1]]
    for k in range(1,50000):
        V=M@V%2
        if any(V.sum(0)==V[[0,L]].sum(0)):
            assert np.array_equal(V,np.c_[v,v[:,0]+v[:,1]])
            break
    else:raise ArithmeticError(L)
    assert k==predicted(L)
    T=np.eye(2*L,dtype=int)
    while k:
        if k%2:T=T@M%2
        M=M@M%2;k//=2
    assert np.array_equal(T,np.eye(2*L,dtype=int))

def predicted(L):
    import math
    m=L
    while m%2==0:m//=2
    power=L//m
    # All primitive roots of a given order up to 25 are handled jointly.
    # Find odd part on the separable quotient omitting factors of order 1,3.
    first=3*max(1,power//2)
    second=2*power if m%3==0 else 1
    factors=3 if m%3==0 else 1
    q=np.zeros((2,m),dtype=int)
    if m==factors:return math.lcm(first,second)
    q[0,0]=1;q[0,factors]=1
    qq=apply(q)
    t=1
    while not np.array_equal(qq,q):
        qq=apply(qq);t+=1
        assert t<50000
    assert t%2==1
    return math.lcm(first,second,power*t)
for L in range(2,26):test(L)
H=np.array([[1,1],[1,-1]])/np.sqrt(2)
S=np.diag([1,1j]);X=H@S@S@H
U=np.diag([1,1,1,-1])@np.kron(H,H)[[0,2,1,3]]
A=U.reshape(2,2,2,2).transpose(0,2,1,3).reshape(4,4)
assert np.allclose(A.T@A,np.eye(4))
R=S@H
assert np.allclose(R.conj().T@X@R,np.array([[0,-1j],[1j,0]]))
print("Dual unitarity, reflector and folded first-return tests passed for lengths 2 to 25")
