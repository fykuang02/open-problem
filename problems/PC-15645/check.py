import numpy as np
rng=np.random.default_rng(15645)
n=12
X=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
H=X+X.conj().T
H[:6,6:]*=1e-7
H[6:,:6]*=1e-7
_,u=np.linalg.eigh(H[:6,:6])
energies=np.linalg.eigvalsh(H[:6,:6])
V=np.vstack([u[:,:2],np.zeros((6,2))])
e,U=np.linalg.eigh(H)
Q=U[:,(e>=energies[0]-.01)&(e<=energies[1]+.01)]
P=Q@Q.conj().T
B=P[:6,:6]
lhs=np.trace(B).real**2-np.trace(B@B).real
rhs=sum((B[i,i]*B[j,j]-abs(B[i,j])**2).real for i in range(6) for j in range(6) if i!=j)
assert abs(lhs-rhs)<1e-10
assert np.trace(B).real+1e-11>=np.linalg.norm(P@V)**2>1.999
print('pair identity and two-vector projection transfer verified')
