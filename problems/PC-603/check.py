"""Finite projected point-ion Coulomb matrix on a four-site plaquette, S_z=0."""
from itertools import combinations,product
import numpy as np

# Dimensionless radial bump amplitudes exp[-1/(1-r^2)] inside the unit ball.
def constants(m):
    x,w=np.polynomial.legendre.leggauss(m)
    x=(x+1)/2
    w=w/2
    density=lambda r:r**2*np.exp(-2/(1-r**2))
    f=density(x)
    Z=w@f
    total=x*(density(np.outer(x,x))@w)
    self_coul=2*np.sum(w*f*total/x)/Z**2
    kinetic=.5*np.sum(w*f*(2*x/(1-x*x)**2)**2)/Z
    return np.array([self_coul,kinetic,np.sum(w*f/x)/Z])

self_coul,k0,ion=constants(164)
assert np.max(abs(constants(123)-constants(164)))<2.e-10
r0=1/32
rplus=1/128
rminus=(1/rplus**2+.02/k0)**(-.5)
assert rminus<rplus
sites=np.array([(0,0,0),(1,0,0),(0,1,0),(1,1,0)])
bonds=[(i,j) for i,j in combinations(range(4),2) if np.linalg.norm(sites[i]-sites[j])==1]
v=np.eye(3,dtype=int)

def orbitals(eps):
    A={}
    rad={}
    for i,c in enumerate(sites):
        A[tuple(c)]=np.eye(4)[i]*np.sqrt(1-6*eps**2)
        rad[tuple(c)]=r0
        for axis,d,j,s in product(range(3),(-1,1),range(3),(-1,1)):
            p=tuple(c+v[axis]*d/2+v[j]*s/16)
            A.setdefault(p,np.zeros(4))[i]=eps/np.sqrt(6)*(1 if d==1 else s)
            rad[p]=rplus if s==1 else rminus
    c,r,U=np.array(list(A)),np.array(list(rad.values())),np.array(list(A.values()))
    assert np.allclose(U.T@U,np.eye(4))
    dist=np.linalg.norm(c[:,None]-c[None,:],axis=2)
    dist[np.diag_indices(len(r))]=r/self_coul
    Coul=1/dist
    iond=np.linalg.norm(c[:,None]-sites[None,:],axis=2)
    iond[iond==0]=r0/ion
    nucleus=(1/iond).sum(axis=1)
    return U,r,Coul,nucleus

states=[sum(1<<i for i in a+b) for a in combinations(range(4),2) for b in combinations(range(4,8),2)]
D=len(states)
def hop(i,j):
    R=np.zeros((D,D))
    for b in (0,4):
        p,q=i+b,j+b
        for k,s in enumerate(states):
            if not s>>q&1:continue
            u=s^(1<<q)
            if u>>p&1:continue
            R[states.index(u^(1<<p)),k]=(-1)**((u&((1<<q)-1)).bit_count()+(u&((1<<p)-1)).bit_count())
    return R

C=np.array([[hop(i,j) for j in range(4)] for i in range(4)])
def lift(h):
    return np.einsum('ij,ijab->ab',h,C)
I=np.eye(D)
Q=sum((C[i,i]-I)@(C[i,i]-I) for i in range(4))
T=[C[i,i] for i in range(4)]+[C[i,j]+C[j,i] for i,j in bonds]
X=sum(t@t for t in T[4:])
Y=np.array([t-I for t in T[:4]]+T[4:])
for eps in (.03,.05,.08,.1):
    U,r,A,V=orbitals(eps)
    P=np.array([U[:,i]*U[:,j] for i,j in [(i,i)for i in range(4)]+bonds])
    Gram=P@A@P.T
    bounds=np.array([24/7]*4+[64/7*eps**4]*4)
    assert np.linalg.eigvalsh(Gram-np.diag(bounds))[0]>0
    assert abs(Gram[4,5])>1.e-12  # distinct bond transition charges
    # Remove common kinetic constant before forming matrices.
    kin=U.T@(U*(k0/r**2)[:,None])
    assert abs(abs(kin[0,1])/eps**2-.01)<1.e-9
    kin[np.diag_indices(4)]=0
    bare=kin-U.T@(V[:,None]*U)
    tensor=np.array([U[:,i]*U[:,j] for i in range(4) for j in range(4)])
    tensor=(tensor@A@tensor.T).reshape(4,4,4,4)
    h0=lift(bare)
    for i,j,k,l in product(range(4),repeat=4):
        h0+=.5*tensor[i,j,k,l]*(C[i,j]@C[k,l]-(j==k)*C[i,l])
    p=P[:4].sum(axis=0)
    h=bare+U.T@((A@p)[:,None]*U)-.5*np.einsum('ikkj->ij',tensor)
    Epol=np.trace(bare)+.5*p@A@p-.5*np.einsum('ikki->',tensor)
    exact=h0-Epol*I
    square=lift(h)-np.trace(h)*I+.5*np.einsum('ij,iab,jbc->ac',Gram,Y,Y,optimize=True)
    assert np.max(abs(exact-square))<1.e-10
    assert np.linalg.eigvalsh(exact-Q-4*eps**4*X)[0]>-1.e-9
    vals=np.linalg.eigvalsh(exact)
    assert abs(vals[0])<1.e-9 and vals[1]>0
    print("epsilon gap/eps^4 mixed-bond/eps^4",eps,round(vals[1]/eps**4,6),round(Gram[4,5]/eps**4,9))
print("Finite Galerkin checks passed.")
