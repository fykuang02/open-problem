"""Three separate checks of the layer and defect steps."""
from itertools import product
import numpy as np
from scipy.special import softmax
from scipy.spatial.distance import cdist
rng=np.random.default_rng(645)
# Odd periodic length. Compact asymmetric spin distribution in R^2.
spins=np.array([[-.8,0.],[0.,.5],[.8,.3]])
weights=np.array([.25,.2,.55])
L=3
rows=np.array(list(product(range(3),repeat=L)))
row_states=spins[rows]
all_idx=np.array(list(product(range(3),repeat=L*L)))
all_spins=spins[all_idx].reshape(-1,L,L,2)
lam=1.3
def energy(S):
    return sum(np.sum((S-np.roll(S,1,axis=ax))**2,axis=(1,2,3)) for ax in (1,2))
logw=np.sum(np.log(weights[all_idx]),axis=1)+2*lam*np.sum(all_spins**2,axis=(1,2,3))
def direct(h):
    return sum(np.exp(logw-.5*lam*energy(all_spins+h)))
def layered(h):
    layers=[row_states+v for v in h]
    M=np.eye(len(rows))
    for j,X in enumerate(layers):
        r=np.sum(np.log(weights[rows]),axis=1)+2*lam*np.sum(row_states**2,axis=(1,2))
        r-=lam/2*np.sum((X-np.roll(X,1,axis=1))**2,axis=(1,2))
        K=np.exp(-lam/2*cdist(X.reshape(27,-1),layers[(j+1)%L].reshape(27,-1),'sqeuclidean'))
        M=M@(np.exp(r)[:,None]*K)
    return np.trace(M)
zero=direct(np.zeros((L,L,2)))
for amp in (.01,.08,.25):
    h=amp*rng.normal(size=(L,L,2))
    p=direct(h)
    q=np.prod([layered(np.tile(v,(L,1,1)))**(1/L) for v in h])
    assert abs(layered(h)/p-1)<1e-11 and p<=q<=zero
    print("shift",amp,"relative partition %.9f layer bound %.9f"%(p/zero,q/zero))

# All Ising states on the same graph.
n=L*L
V=np.arange(n).reshape(L,L)
B=np.vstack([np.eye(n)-np.eye(n)[np.roll(V,1,axis=ax).ravel()] for ax in (0,1)])
D=B.T@B
e,U=np.linalg.eigh(D)
S=np.array(list(product([-1.,1.],repeat=n)))
P=S@(U[:,1:]*np.sqrt(e[1:]))
def factor(w):
    return np.linalg.eigvalsh(lam*(P.T*w)@P)[-1]
deleted=[0,2,4,10,12]
C=(B[deleted]@np.linalg.pinv(D)@B[deleted].T)
rho=np.linalg.eigvalsh(C)[-1]
assert rho<1
for lam in (.1,.36,1.1):
    Q=.5*lam*(S@B.T)**2
    w=softmax(-Q.sum(axis=1))
    assert factor(w)<1+1.e-10
    u=softmax(-Q.sum(axis=1)+Q[:,deleted].sum(axis=1))
    detbound=np.linalg.det(np.eye(len(C))-C)**(-.5)/(1-rho)
    assert factor(u)<detbound
    print("coupling %.2f free %.8f deleted %.8f bound %.6f"%(lam,factor(w),factor(u),detbound))
    edges=[0,1,4,6,9,11,12,14]
    delta=np.array(list(product([-.03,.03],repeat=len(edges))))
    W=softmax(-Q.sum(axis=1)-delta@Q[:,edges].T,axis=1)
    R=np.sum(W**2/w,axis=1)
    f=np.array([factor(u) for u in W])
    assert np.all(f**2<=16*R+1.e-10)
    # The exact centered-sign expectation drops the log-partition by Jensen.
    cq=Q[:,edges]-w@Q[:,edges]
    mgf=sum(w*np.prod(np.cosh(2*.03*cq),axis=1))
    assert R.mean()<=mgf+1.e-10
    print("  mean squared density %.9f Jensen check %.9f max factor %.8f"%(R.mean(),mgf,f.max()))
