"""Projected triangular torus and a separate weighted-shift test."""
from itertools import combinations,product
from math import pi
import numpy as np

L=3
N=L*L
Norb=2*N
a=(1,0)
def R(z):return ((-z[0]-z[1])%L,z[0]%L)
def Rq(q):return (-q[1]%L,(q[0]-q[1])%L)
def add(x,y):return ((x[0]+y[0])%L,(x[1]+y[1])%L)
def neg(x):return (-x[0]%L,-x[1]%L)
def ix(x):return L*x[0]+x[1]
axes=[a,R(a),R(R(a))]
dirs=axes+list(map(neg,axes))
sites=list(product(range(L),repeat=2))
def bit(s,i):return (s>>i)&1
def ann(s,i):
    if not bit(s,i):return None
    return s^(1<<i),(-1)**((s&((1<<i)-1)).bit_count())
up=[(1<<x)+(1<<y) for x,y in combinations(range(N),2)]
basis=[s+(1<<(N+i)) for s in up for i in range(N) if not bit(s,i)]
M=len(basis)
look={s:i for i,s in enumerate(basis)}
occ=np.array([[bit(s,i)+bit(s,i+N) for i in range(N)] for s in basis])
def pair(i,j):
    A=np.zeros((N,M))
    for k,s in enumerate(basis):
        for u,v in [(i,j),(j,i)]:
            x=ann(s,v+N)
            if x is None:continue
            y=ann(x[0],u)
            if y is None:continue
            A[y[0].bit_length()-1,k]+=x[1]*y[1]/np.sqrt(2)
    return A
def hop(i,j):
    A=np.zeros((M,M))
    for k,s in enumerate(basis):
        if occ[k,i]:continue
        for off in (0,N):
            x=ann(s,j+off)
            if x is None:continue
            t=x[0]+(1<<(i+off))
            A[look[t],k]=x[1]*ann(t,i+off)[1]
    return A+A.T
P={}
H=np.zeros((M,M))
for z in sites:
    i=ix(z)
    for u in axes:
        j=ix(add(z,u))
        P[i,j]=P[j,i]=pair(i,j)
        H+=.24*hop(i,j)-P[i,j].T@P[i,j]+.67*np.diag(occ[:,i]*occ[:,j])
for z in sites:
    m=ix(z)
    for u,v in combinations(dirs,2):
        i,j=ix(add(z,u)),ix(add(z,v))
        S=P[i,m].T@P[m,j]
        H-=.033*hop(i,j)*(1-2*occ[:,m])+.110*(S+S.T)
assert np.allclose(H,H.T)
E,U=np.linalg.eigh(H)
V=U[:,E<E[0]+1e-8]
D=V.shape[1]
def star(A):return A.T.conj()
def v2(X):return (np.linalg.norm(X@V)**2)/D
def ev(X):return np.trace(star(V)@X@V)/D
def comm(A,B):return A@B-B@A
def energy(X):
    W=X@V
    return (np.vdot(W,H@W)-E[0]*np.vdot(W,W)).real/D
def check(X):
    d=ev(comm(star(X),comm(H,X)))
    assert abs(d-energy(X)-energy(star(X)))<1e-11
omega=np.exp(2j*pi/3)
print("3x3 test with three particles, Hilbert dimension and ground multiplicity",M,D)
for q in sites:
    if q==Rq(q):continue
    qs=[q,Rq(q),Rq(Rq(q))]
    modes=[sum(np.exp(-2j*pi*np.dot(x,k)/L)*P[ix(x),ix(add(x,d))] for x in sites)/N
           for k,d in zip(qs,axes)]
    A=[star(x)@x for x in modes]
    B=star(modes[1])@modes[0]
    Rop=A[0]+omega*A[1]+omega**2*A[2]
    p=ev(A[0]).real
    z=ev(A[0]@A[1]).real
    assert max(abs(ev(aa)-p) for aa in A)<1e-11
    assert abs(v2(Rop)+v2(star(Rop))-6*(v2(A[0])-z))<1e-11
    assert abs(v2(B)-z)<=24/N and abs(v2(star(B))-z)<=24/N
    check(B)
    check(Rop)
    assert p*p<=v2(A[0])+1e-11
    print(q,"p, rotation sum, difference-momentum sum",*[round(t,9) for t in (p,v2(Rop)+v2(star(Rop)),v2(B)+v2(star(B)))])
for L0 in (60,120,180):
    fixed=[(x,y) for x,y in product(range(L0),repeat=2) if (x+y)%L0==0 and (x-2*y)%L0==0]
    assert len(fixed)==3
    print(L0,"fixed momenta",fixed)

# Weighted cyclic shifts, unrelated to the spectrum of the triangular torus.
for n in (256,1024,4096):
    t=.5+.49*np.sin(2*pi*np.arange(n)/n)
    u=np.clip((t-.10)/.10,0,1)
    r=u*u*(3-2*u)
    chi=np.clip((t-.25)/.10,0,1)
    v=np.ones(n)/np.sqrt(n)
    y=v.copy()
    w=chi*v
    step=int(np.sqrt(n))
    comm_norm=np.max(np.abs(np.roll(chi,-1)-chi)*r)
    for j in range(step):
        assert np.linalg.norm(chi*y-w)<=j*comm_norm+1e-12
        y=np.roll(r*y,1)
        w=np.roll(r*w,1)
    assert np.linalg.norm(y)>.5
    print("cyclic shift",n,"power",step,"norm",round(np.linalg.norm(y),7))
