"""Finite kernel and thermal projection checks, requiring NumPy."""
from itertools import product
import numpy as np

rng=np.random.default_rng(91712)
def checkkernel(L,j):
    N=L**3
    orig=list(product(range(L),repeat=3))
    coords=np.array(orig)
    dims=(L,L,L)
    def mat(z,r):
        a=np.zeros(N)
        w=(np.array(z)+np.array(list(product(range(r),repeat=3))))%L
        a[np.ravel_multi_index(w.T,dims)]=1/r**3
        return np.outer(a,a)
    A=np.zeros((N,N))
    K=A.copy()
    P=A.copy()
    lam=(2*j)**3/(2*np.sqrt(3)*j)**5
    for z in orig:
        B=mat(z,2*j)
        K+=mat(z,j)-B
        if max(z)<=L-2*j:
            A+=sum(mat(np.add(z,d),j) for d in product([0,j],repeat=3))/8-B
        P+=B
    d=np.abs(coords[:,None,:]-coords)
    r=np.linalg.norm(d,axis=2)
    rt=np.linalg.norm(np.minimum(d,L-d),axis=2)
    use=r>0
    assert np.min(r[use]**-5+lam*A[use])>=-1e-12
    assert np.min(rt[use]**-5-lam*P[use])>=-1e-12
    assert np.max(np.abs(A.sum(axis=0)))<1e-12
    assert np.min(np.linalg.eigvalsh(A))>=-1e-10
    assert np.abs(K-A).sum()<=2*(N-(L-2*j+1)**3)+1e-9
    print('windows',L,j,'seam l1',round(np.abs(K-A).sum(),6))
checkkernel(3,1)
checkkernel(5,2)
coords=np.array([[sum(((i>>(3*k+r))&1)<<k for k in range(4)) for r in range(3)]for i in range(16**3)])
for k in [2**r for r in range(12)]:
    dims=np.ptp(coords.reshape(-1,2*k,3),axis=1)+1
    assert np.max(dims)<=2*(2*k)**(1/3)+1e-10
assert np.all(np.linalg.norm(coords[1::2]-coords[::2],axis=1)==1)
print('Morton tile geometry through 4096 sites OK')
for n in (3,6,8):
    S=np.array(list(product([-1.,1.],repeat=n)))
    X=S/np.sqrt(n)
    p=rng.dirichlet(np.ones(len(S))*.27)
    def cov(V):
        U=V-p@V
        return (U*p[:,None]).T@U
    Y=(X[:,None,:]*X[:,:,None]).reshape(len(X),-1)
    D=cov(Y)
    a=p@Y
    Q=X@X.T
    W=p@(Q**4)@p-(p@(Q**2)@p)**2
    assert abs(W-(D*D).sum()-2*a@D@a)<1e-12
    v=np.linalg.eigh(a.reshape(n,n))[1][:,-1]
    t=X@v
    Z=S*t[:,None]
    H=cov(Z)
    assert np.linalg.norm(H)<=n*np.sqrt(W)+1e-10
    for j in range(1,n+1):
        R=Z[:,:j]@Z[:,:j].T/j
        h=H[:j,:j]
        z=p@Z[:,:j]
        assert abs(p@(R*R)@p-(p@R@p)**2-((h*h).sum()+2*z@h@z)/j**2)<1e-11
    print('compression',n,'W',round(W,7))
