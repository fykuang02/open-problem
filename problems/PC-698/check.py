"""Small-volume checks of ingredients, without simulating thermalization."""
import numpy as np
from itertools import product
rng=np.random.default_rng(698)
for n in (19,41,79):
    m=1+.01*rng.random(n)
    idx=np.array([1,n//3,2*n//3,n-2])
    m[idx]+=.4
    b=1000
    K=np.diag(np.full(n,b+2))-np.eye(n,k=1)-np.eye(n,k=-1)
    def mat(x):
        return K/np.sqrt(x[:,None]*x[None,:])
    E,U=np.linalg.eigh(mat(m))
    P=U[:,:4]@U[:,:4].T
    gap=E[4]-E[3]
    err=np.linalg.norm(P-np.diag(m>1.3),2)
    assert err<20/b and gap>.2*b
    i=idx[0]
    de=np.eye(n)[i]*1e-7
    d=(np.linalg.eigvalsh(mat(m+de))-np.linalg.eigvalsh(mat(m-de)))/(2e-7)
    rel=np.linalg.norm(d+E*U[i]**2/m[i])/np.linalg.norm(d)
    assert rel<1.e-4
    A=m[idx,None]*U[idx]
    fourth=np.mean([sum((np.array(s)@A)**4) for s in product((-1,1),repeat=4)])
    bound=3*sum((A**2).sum(axis=0)**2)
    assert fourth<=bound
    print("N",n,"gap %.5f projector %.4e derivative error %.3e fourth/bound %.4f"%
          (gap,err,rel,fourth/bound))
