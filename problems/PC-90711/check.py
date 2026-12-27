from itertools import combinations,product
import numpy as np
# Brute force average over all uncertain bonds of a four-disk configuration.
def weights(q,M):
    n=len(q)
    vals=np.array([np.exp(-np.sum((x-q[0])**2)/8) for x in q])
    edges=[]
    for i,j in combinations(range(n),2):
        r=np.linalg.norm(q[i]-q[j])
        p=1 if r<=1.1 else 0 if r>=2 else 1/(1+np.exp(1/(2-r)-1/(r-1.1)))
        edges.append((i,j,p))
    result=np.zeros(n)
    for b in product([0,1],repeat=len(edges)):
        groups=[{i} for i in range(n)]
        prob=1
        for flag,(i,j,p) in zip(b,edges):
            prob*=p if flag else 1-p
            if flag:
                new=groups[i]|groups[j]
                for k in new: groups[k]=new
        if prob:
            result+=prob*np.array([vals[list(g)].mean() if len(g)<=M else 0 for g in groups])
    return result
q=np.array([[0.,0.],[1.,0.],[1.,1.31],[2.47,1.31]])
v=np.array([[1.,0.],[-1.,1.],[2.,1.],[-.3,.7]])
for M in (2,3,4):
    w=weights(q,M)
    assert abs(w[0]-w[1])<1.e-12
    post=v.copy()
    post[:2,0]=v[1::-1,0]
    assert abs(w@(v-post)[:,0])<1.e-12
    J=np.empty((4,4,2))
    for j,k in product(range(4),range(2)):
        h=q*0; h[j,k]=1.e-5
        J[:,j,k]=(weights(q+h,M)-weights(q-h,M))/2.e-5
    assert np.max(abs(J[0]-J[1]))<1.e-9
    assert np.max(abs(J.sum(axis=1)))<1.e-7
    # Tensor Gauss-Hermite rule, exact for fourth-order moments.
    pts,p=np.polynomial.hermite_e.hermegauss(3)
    p=p/np.sqrt(2*np.pi)
    val=0
    for ind in product(range(3),repeat=8):
        a=pts[list(ind)].reshape(4,2)
        val+=np.prod(p[list(ind)])*np.einsum("i,jk,ijk",a[:,0],a,J)**2
    B=J[:,:,0]
    assert abs(val-(np.trace(B)**2+np.sum(J*J)+np.trace(B@B)))<1.e-8
    print("cutoff",M,"collision, contact row, translation and velocity identities OK")
