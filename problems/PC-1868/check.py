"""Synthetic cross-calibration on a disordered 3D elastic scalar network."""
from itertools import product
import numpy as np

rng=np.random.default_rng(632086)
eig=np.linalg.eigvalsh
norm=lambda X: np.linalg.norm(X,2)
inv=np.linalg.inv
sym=lambda M: .5*(M+M.T)
b,c,d=.55,1.7,3.4
def power(M,a):
    l,u=np.linalg.eigh(sym(M))
    assert min(l)>0
    return (u*l**a)@u.T

def specimen(n,m):
    N=n**3
    P=np.linalg.qr(np.ones((N,1)),mode="complete")[0][:,1:]
    bonds=[]
    for i in product(range(n),repeat=3):
        for e in np.eye(3,dtype=int):
            j=(np.array(i)+e)%n
            bonds.append(P[np.ravel_multi_index(i,(n,)*3)]-
                         P[np.ravel_multi_index(j,(n,)*3)])
    edges=np.array(bonds)
    B=edges[rng.choice(len(edges),m,replace=False)].T*rng.uniform(.35,.6,m)
    A=edges.T@(rng.uniform(.35,.6,len(edges))[:,None]*edges)
    F=np.linalg.solve(A,B)
    D=np.diag(np.linspace(.72,2.5,m)+np.diag(B.T@F))
    return A,B,D

def observe(A,B,D):
    H=np.block([[A,B],[B.T,D]])
    lam,P=np.linalg.eigh(H)
    assert min(lam)>0
    # Matrix samples of host spectral measures, obtained from full modes.
    n=len(A)
    W=np.sum(P[n:]**2,axis=0)
    G=[(P[:n]/(lam+s))@P[:n].T for s in (0,b,c,d)]
    return G,np.sum((W>.1)&(W<.9))

def reconstruct(G,eps):
    I=np.eye(len(G[0]))
    Y=[]
    E=[]
    for g,s in zip(G,(0,b,c,d)):
        e=eps
        m=eig(g)[0]
        assert m>e
        e=e/(m*(m-e))
        T=sym(inv(g)-s*I)
        m=eig(T)[0]
        assert m>e
        Y.append(sym(inv(T)))
        E.append(e/(m*(m-e)))
    X=(Y[0]-Y[1])/b
    Z=(Y[1]-Y[2])/(c-b)
    L=(X-Z)/c
    R=X-c*L
    J=(L-(Z-(Y[2]-Y[3])/(d-c))/(d-b))/d
    ex=(E[0]+E[1])/b
    ez=(E[1]+E[2])/(c-b)
    el=(ex+ez)/c
    er=ex+c*el
    l,U=np.linalg.eigh(L)
    U=U[:,l>el]
    L=U.T@L@U
    R=U.T@R@U
    J=U.T@J@U
    residual=sym(J-L@inv(R+d*L)@L)
    K=sym(power(L,-.5)@R@power(L,-.5))
    I=np.eye(len(K))
    Q=power((K+b*I)@(K+c*I),.5)
    N=sym(inv(K)+Q@L@Q)
    ell=min(eig(L))-el
    assert ell>0
    ek=er/ell+norm(R)*el/ell**2
    lo,hi=np.array([min(eig(K)),max(eig(K))])+np.array([-ek,ek])
    assert lo>0
    qmax=((hi+b)*(hi+c))**.5
    eq=(2*hi+b+c)*ek/(2*((lo+b)*(lo+c))**.5)
    en=ek/lo**2+3*el*qmax**2+2*qmax*norm(L)*eq
    return eig(N),en,eig(residual)

def reference(A,B,D):
    # Independent constrained-displacement calibration.
    T=np.vstack((-np.linalg.solve(A,B),np.eye(len(D))))
    H=np.block([[A,B],[B.T,D]])
    J=power(T.T@H@T,-.5)
    return eig(sym(J@T.T@T@J))

maxerr,maxnoise,maxbound=0,0,0
mixed=0
for m in (3,5,7,8):
    for trial in range(5):
        A,B,D=specimen(4,m)
        direct=reference(A,B,D)
        G,t=observe(A,B,D)
        mixed+=t
        N,_,res=reconstruct(G,2.e-14)
        assert len(N)==m and max(abs(res))<5.e-10
        maxerr=max(maxerr,max(abs(N-direct)))
        noisy=[]
        for g in G:
            dg=sym(rng.normal(size=g.shape))
            noisy.append(g+1.e-11*dg/norm(dg))
        nn,en,_=reconstruct(noisy,1.001e-11)
        assert len(nn)==m and max(abs(nn-direct))<=en
        maxnoise=max(maxnoise,max(abs(nn-direct)))
        maxbound=max(maxbound,en)
assert maxerr<1.e-9
print("20 networks, mixed modes (10-90 percent core weight):",mixed)
print("max inverse squared frequency error, clean < 1e-9")
print("max noisy error and largest bound: %.3g %.3g"%(maxnoise,maxbound))
# One pair sharing a dipole. Distinct stiffness mixes the null direction.
A,B,D=specimen(4,3)
B[:,2]=B[:,0]
D[2,2]=D[0,0]+1.0
G,_=observe(A,B,D)
n,_,res=reconstruct(G,2.e-14)
assert len(n)==2 and max(res)>1.e-6
print("shared dipole, split stiffness: rank",len(n),"residual %.6g"%max(res))
# Equal stiffness gives a dark antisymmetric mode. Exact nonidentification.
D[2,2]=D[0,0]
G,_=observe(A,B,D)
Bc=B[:,:2].copy()
Bc[:,0]*=2**.5
Gc,_=observe(A,Bc,D[:2,:2])
n,_,res=reconstruct(G,2.e-14)
assert len(n)==2 and norm(res)<5.e-10
assert max(norm(x-y) for x,y in zip(G,Gc))<1.e-12
assert max(abs(n-reference(A,Bc,D[:2,:2])))<1.e-9
print("shared dipole, equal stiffness: rank 2, indistinguishable from two cores")
def depth2(A,B,D):
    # Five response matrices yield moments through degree 3.
    p=len(A)
    H=np.block([[A,B],[B.T,D]])
    samples=np.array([0.,.3,1.,2.,4.])
    moments=[np.zeros_like(A) for _ in range(4)]
    for i,s in enumerate(samples):
        G=inv(H+s*np.eye(len(H)))[:p,:p]
        Y=inv(inv(G)-s*np.eye(p))
        denom=np.prod(np.delete(samples-s,i))
        for j in range(4):
            moments[j]+=(-s)**j*Y/denom
    L,R=[sym(np.block([[moments[i+j+k] for j in range(2)]
                       for i in range(2)])) for k in range(2)]
    ell,U=np.linalg.eigh(L)
    U=U[:,ell>1.e-9]
    L=U.T@L@U
    K=sym(power(L,-.5)@U.T@R@U@power(L,-.5))
    kl,ku=np.linalg.eigh(K)
    q=(ku*np.sqrt(np.prod(kl[:,None]+samples[None,1:],axis=1)))@ku.T
    P=U[:p]@power(L,.5)@q
    return eig(sym(inv(K)+P.T@P))

D[2,2]=D[0,0]+1.0
full=depth2(A,B,D)
assert len(full)==3 and max(abs(full-reference(A,B,D)))<1.e-7
print("split stiffness recovered with five matrix samples, including all three cores")
