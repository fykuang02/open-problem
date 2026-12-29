import numpy as np
from itertools import product
rng=np.random.default_rng(2698)
def unitary():
    a=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    return np.linalg.qr(a)[0].reshape(2,2,2,2)[:,:,0,:]
L=4
G=[unitary() for _ in range(2*L)]
amp=np.array([1,0],complex)[None,:]
for g in G:amp=np.einsum('xi,api->xap',amp,g).reshape(-1,2)
p=np.sum(abs(amp)**2,axis=1)
sgn=1-2*np.array(list(product((0,1),repeat=2*L)))
C=sgn[:,:L].T@(p[:,None]*sgn[:,L:][:,::-1])
assert np.linalg.svd(C,compute_uv=False).sum()<=L+1e-12
def channel(g,r,insert=False):
    return np.einsum('api,ij,aqj,a->pq',g,r,g.conj(),[1,-1 if insert else 1])
for v in np.eye(L):
    R=np.diag([1.,0.])
    F=R*0
    for g,w in zip(G[:L],v):
        F=channel(g,F)+w*channel(g,R,True)
        R=channel(g,R)
    ans=[]
    for g in G[L:]:
        ans.append(np.trace(channel(g,F,True)))
        F=channel(g,F)
    assert np.allclose(ans[::-1],C.T@v,atol=1e-13,rtol=0)
M=rng.normal(size=(8,8))
Q=np.linalg.qr(M@rng.normal(size=(8,4)))[0]
R=M-Q@(Q.T@M)
z=np.array(list(product((-1,1),repeat=8)))
a=np.sum((z@R)*z,axis=1)+np.trace(Q.T@M@Q)
assert abs(a.mean()-np.trace(M))<1e-12 and a.var()<=2*np.linalg.norm(R)**2
print('two rows of four, all column contractions verified')
print('256 residual probes: mean identity and variance bound passed')
