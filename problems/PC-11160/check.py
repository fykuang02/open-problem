import numpy as np
from itertools import product
I = np.eye(2)
X = I[::-1]
Z = np.diag([1,-1])
rng = np.random.default_rng(11160)
a = rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
rho = a@a.conj().T
ops = [np.kron(w,I) for w in (I,X,Z,X@Z)]
twirl = sum(w@rho@w.T for w in ops)/4
assert np.allclose(twirl,np.kron(I/2,np.trace(rho.reshape(2,2,2,2),axis1=0,axis2=2)))
for m in range(2,7):
    size = 2**(1+m)
    t = np.zeros((size,size))
    for j in range(m):
        mask = (1<<m)|(1<<j)
        for i in range(size):
            if (i&mask)==0:
                t[np.ix_([i,i|mask],[i,i|mask])] += .5
    lam = np.linalg.eigvalsh(t)[-1]
    assert abs(lam-(m+1)/2)<1e-11
    s = .9/m
    weights = [1-m*s]+[s]*m
    flags = {}
    for dest in product(range(m+1),repeat=3):
        key = tuple(y==1 for y in dest)
        flags[key] = flags.get(key,0)+np.prod([weights[y] for y in dest])
    assert all(abs(v-s**sum(z)*(1-s)**(3-sum(z)))<1e-12 for z,v in flags.items())
    print("receivers %d  norm %.4f  fidelity bound %.7f"%(m,lam,lam/m))
