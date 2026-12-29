import numpy as np
# Bipartite ring as a sign and normalization test only.
L=4
idx=np.arange(1<<(2*L))
def destroy(j):
    A=np.zeros((len(idx),len(idx)))
    k=idx[(idx>>j)&1==1]
    A[k^(1<<j),k]=[(-1)**int(i&((1<<j)-1)).bit_count() for i in k]
    return A
c=np.array([destroy(i) for i in range(2*L)])
n=np.array([(idx>>i)&1 for i in range(2*L)])
W=np.sum((n[:L]-.5)*(n[L:]-.5),axis=0)
s=(-1)**np.arange(L)
for j in range(2):
    a=c[L*j:L*(j+1)]
    occ=n[L*(1-j):L*(2-j)]
    R=(occ-.5)[:,None,:]*a
    x,y=np.sum(a,axis=0)/2,np.sum(a*s[:,None,None],axis=0)/2
    r,u=np.sum(R,axis=0)/2,np.sum(R*s[:,None,None],axis=0)/2
    D=np.diag(s@occ/L)
    assert np.allclose(r@r.T+r.T@r,np.eye(len(idx))/4)
    assert np.allclose(y.T@r+r@y.T,D)
    assert np.allclose((W[:,None]-W[None,:])*(y.T@x),u.T@x+r@y.T-D)
print("Two spins and 256 Fock states. CAR, density contraction and interaction commutator passed.")
