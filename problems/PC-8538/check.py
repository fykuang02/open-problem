"""Exact local identities and small open chains. Python, SymPy, NumPy."""
import os
for key in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from functools import reduce
import sympy as sy

def exact():
    d,c,g=sy.symbols('d c g',real=True)
    u=sy.Rational(1,2)
    a=c+d*u
    R=sy.Matrix([[a,0,0,0],[0,u,1,0],[0,1,u,0],[0,0,0,a]])
    D=sy.diag(d*c+(d*d-1)*u,c,c,d*c+(d*d-1)*u)
    z=sy.diag(1,-1)
    p=sy.eye(2)
    k=sy.kronecker_product
    W=k(c*p+g*z,p)
    h=sy.Matrix([[d,0,0,0],[0,-d,2,0],[0,2,-d,0],[0,0,0,d]])/4
    S=sy.eye(4)
    S.row_swap(1,2)
    S=k(p,S)
    R1=k(R,p)
    D1=k(D,p)
    R2=S*R1*S
    D2=S*D1*S
    def comm(A,B):return A*B-B*A
    def verify(A):
        assert all(sy.rem(sy.expand(x),c*c-(3+d*d)/4,c)==0 for x in A)
    verify(2*comm(k(p,h),R2*R1)-R2*D1+D2*R1)
    verify(comm(k(p,g*z),R*W*R)+D*W*R-R*W*D)
    for i in range(2):
        for j in range(2):
            U=k(sy.eye(2)[:,i]*sy.eye(2)[j,:],p)
            V=R*U*D-D*U*R
            verify(V[:2,:2]+V[2:,2:])
    print("Bulk, field and all four far-end identities hold symbolically.")

I=np.eye(2)
X=np.array([[0,1.],[1.,0]])
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1.,-1.])
def K(*a):return reduce(np.kron,a)
def on(A,k,n):return K(np.eye(1<<k),A,np.eye(1<<(n-k-1)))
def construct(n,d,g,u):
 c=np.sqrt(1+(d*d-1)*u*u)
 a=c+d*u
 R=np.array([[a,0,0,0],[0,u,1,0],[0,1,u,0],[0,0,0,a]])
 h=(K(X,X)+K(Y,Y)+d*K(Z,Z)).real/4
 H=sum(K(np.eye(1<<i),h,np.eye(1<<(n-2-i))) for i in range(n-1))
 B=on(Z,0,n)
 T=K(c*I+2*g*u*Z,np.eye(1<<n))
 for k in range(n):
    A=sum(K(np.eye(2)[[i]].T@np.eye(2)[[j]],on(R[2*i:2*i+2,2*j:2*j+2],k,n)) for i in range(2) for j in range(2))
    T=A@T@A
 D=1<<n
 T=(T[:D,:D]+T[D:,D:])/2
 return H,H+g*B/2,T,B

def gibbs(H,beta):
    e,V=np.linalg.eigh(H)
    r=np.exp(-beta*(e-min(e)))
    return (V*r)@V.T/sum(r)

def test(n,d,g,beta):
    H,F,T,B=construct(n,d,g,.5)
    assert np.linalg.norm(T@F-F@T)<1.e-11*np.linalg.norm(T)
    r0=gibbs(H,beta)
    rg=gibbs(F,beta)
    e,V=np.linalg.eigh(F)
    blocks=np.abs(e[:,None]-e[None,:])<1.e-10
    timeavg=np.sum((V.T@r0@V)*(V.T@B@V)*blocks)/2
    eq=np.trace(rg@B)/2
    print(f"L={n} Delta={d:g} g={g:g} beta={beta:g} mean={timeavg:.8f} Gibbs={eq:.8f} gap={timeavg-eq:.8f}")
    c=np.sqrt(3+d*d)/2
    if g<7*max(1,c):return
    l,U=np.linalg.eigh(T)
    assert sum(l>0)==2**(n-1)
    Q=(U*np.sign(l))@U.T
    delta=4*c/np.sqrt(9*g*g-25*c*c)
    assert np.linalg.norm(Q-B,2)<=delta+1.e-10
    assert np.linalg.norm(Q@F-F@Q)<1.e-8
    x=beta*g/2
    lower=.5*(np.log(np.cosh(x))/x-min(x/(2*g*g),1/g))-delta*min(x,1)
    assert timeavg-eq>=lower>0 and abs(timeavg)<delta
    print(f"  distance={np.linalg.norm(Q-B,2):.7f}, upper={delta:.7f}, guaranteed gap={lower:.7f}")

exact()
for n in (2,4,6,8):
    test(n,.3,.6,1.)
    test(n,.3,7.,1.)
for d in (-2.,1.,2.):
    for beta in (.01,.23,2.):test(5,d,10.,beta)
print("All checks passed. The benchmark rows are finite-size diagnostics only.")
