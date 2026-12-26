import numpy as np
from itertools import product
rng=np.random.default_rng(11158)
X=np.array([[0.,1.],[1.,0.]])
Z=np.diag([1.,-1.])
Y=1j*X@Z
for n in (3,4,5,6):
    def on(i,a):
        return np.kron(np.eye(2**i),np.kron(a,np.eye(2**(n-i-1))))
    delta=.09
    z=[on(i,Z) for i in range(n)]
    H=-sum(z[i]@z[i+1] for i in range(n-1)).astype(complex)
    for i in range(n):
        for a in (X,Y,Z):
            H+=rng.uniform(-delta,delta)*on(i,a)
            if i+1<n:
                for c in (X,Y,Z):
                    H+=rng.uniform(-delta,delta)*on(i,a)@on(i+1,c)
    E,U=np.linalg.eigh(H)
    sums=sorted(E[i]+E[j] for i in range(len(E)) for j in range(i+1))
    assert min(np.diff(sums))>1e-11
    v=np.zeros((n,len(E)))
    escape=np.zeros(len(E))
    for i in range(n):
        M=abs(U.conj().T@z[i]@U)**2
        np.fill_diagonal(M,0)
        v[i]=M.sum(axis=0)
        escape+=(M/(1+np.exp(2*(E[:,None]-E[None,:])))).sum(axis=0)
    good=0
    for i in range(n):
        eps=delta/32
        if min(abs(H[j,j^(1<<(n-1-i))]) for j in range(len(E)))>=eps:
            good+=1
            J=2+21*delta
            assert np.min(v[max(0,i-1):i+2].sum(axis=0))>=eps**2/(8*J**2)
    print("sites",n,"good",good,"min variance sum %.6g min escape %.6g"%(v.sum(axis=0).min(),escape.min()))
