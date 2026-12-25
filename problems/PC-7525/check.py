"""Check interval-projector estimates and all consecutive-prefix overlaps in a toy instance."""
import numpy as np
from itertools import product
from scipy.linalg import svdvals

def verify_cut(n):
    k=np.arange(n)*2*np.pi/n+np.pi/n
    fourier=np.exp(1j*np.outer(np.arange(n),k))/np.sqrt(n)
    ratios=[]
    for m in [2,n//5,n//2,n-1]:
        P=fourier[:,:m]@fourier[:,:m].conj().T
        for l in [1,n//3,n//2]:
            G=P[:l,l:]
            t=svdvals(G).sum()
            assert t<=2*(1+np.log(n))
            p=np.linalg.eigvalsh(P[:l,:l]).clip(0,1)
            assert sum(np.log(1+2*np.sqrt(p*(1-p))))<=2*t+1.e-5
            ratios.append(t/(1+np.log(n)))
    print("N",n,"max ratio",round(max(ratios),8))

def pf(A):
    if len(A)==0:return 1
    return sum((-1)**(i+1)*A[0,i]*pf(np.delete(np.delete(A,[0,i],0),[0,i],1)) for i in range(1,len(A)))

def kron(seq):
    u=np.array([[1]])
    for v in seq:u=np.kron(u,v)
    return u

def test(l,rng):
    X=np.array([[0,1],[1,0]])
    Y=np.array([[0,-1j],[1j,0]])
    Z=np.diag([1,-1])
    I=np.eye(2)
    c=np.array([kron([Z]*j+[p]+[I]*(l-j-1)) for j in range(l) for p in (X,Y)])
    vac=np.eye(1,2**l).ravel()
    refs=[rng.integers(-3,4,size=(count,2*k)).astype(float) for count,k in [(2,l-1),(3,l)]]
    refs[0]=np.pad(refs[0],((0,0),(0,2)))
    refs=[r/np.linalg.norm(r,axis=1)[:,None] for r in refs]
    V=[]
    for r in refs:
        g=np.eye(2**l)
        for v in r:g=g@np.einsum("i,ijk->jk",v,c)
        V.append(g)
    T=c[:,:,0]
    matrix=T.conj()@T.T
    err=0.
    for x in product([0,1],repeat=l):
        kx=sum(a*2**(l-1-i) for i,a in enumerate(x))
        for y in product([0,1],repeat=l):
            ky=sum(a*2**(l-1-i) for i,a in enumerate(y))
            occ=lambda u:[np.eye(2*l)[2*i] for i,b in enumerate(u) if b]
            seq=np.array([*occ(x)[::-1],*refs[0][::-1],*refs[1],*occ(y)])
            a=np.triu(seq@matrix@seq.T,1)
            predicted=0 if len(a)%2 else pf(a-a.T)
            target=np.vdot(V[0][:,kx],V[1][:,ky])
            err=max(err,abs(target-predicted))
    print("modes",l,"all overlaps correct",err<1.e-12)
    assert err<1.e-12

if __name__=="__main__":
    for n in (16,32,64,128):verify_cut(n)
    for n in (2,3):test(n,np.random.default_rng(128))
    print("PASS")
