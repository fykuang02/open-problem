import numpy as np
from itertools import product
eta=.16
u=eta*(1-eta)
b=1-4*u
C=(1-b)*(2-1-b)/16
X=np.array([np.roll([np.sqrt(1-eta),1j**r*np.sqrt(eta)],j) for j,r in product(range(2),range(4))])
rng=np.random.default_rng(9458)
for k in range(16):
    v=np.array([1.,0.,0.,0.]) if k==0 else rng.normal(size=4)+1j*rng.normal(size=4)
    v=v/np.linalg.norm(v)
    rho=v.reshape(2,2)@v.reshape(2,2).conj().T
    p=np.trace(rho@rho).real
    vals=[]
    ent=[]
    for x,y in product(X,repeat=2):
        s=np.kron(x,y)
        a=np.vdot(v,s)*v
        Q=lambda z:np.eye(2)-np.outer(z,z.conj())
        vals.append(np.linalg.norm(np.kron(Q(x),Q(y))@a)**2)
        z=s+(np.exp(-.73j)-1)*a
        ent.append(2*abs(np.linalg.det(z.reshape(2,2)))**2)
    assert np.mean(vals)+1e-12>=C*(2-p)
    if k==0:
        assert abs(np.mean(vals)-C)<1e-12
        assert abs(np.mean(ent)-8*np.sin(.73/2)**2*C)<1e-12
print('64 preparations per eigenvector, 16 eigenvectors')
print('minimum curvature',round(C,9),'finite-time identity passed')
