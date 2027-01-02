"""Test line spanning, projection bounds and edge inequalities."""
from itertools import combinations, product
import numpy as np

basis = np.eye(4)
edges = list(combinations(range(4),2))
E = np.array([basis[i]-basis[j] for i,j in edges])/np.sqrt(2.)
g = set()
for phases in product(range(4), repeat=4):
    active = tuple(k for k,(i,j) in enumerate(edges) if phases[i]!=phases[j])
    if active: g.add(active)
mins = [np.linalg.eigvalsh(E[list(h)].T@E[list(h)])[1] for h in g]
assert len(g)==14 and min(mins)>.49
print("nonconstant masks",len(g),"min positive frame eigenvalue",round(min(mins),9))
rng=np.random.default_rng(2342)
for L in (4,5,7):
    x=rng.normal(size=(L,L,L,4))
    x-=x.mean(axis=-1,keepdims=True)
    x-=x.mean(axis=(0,1,2),keepdims=True)
    A=0.
    for (i,j),e in zip(edges,E):
        s=(basis[i]-basis[j])[:3].astype(int)
        y=x@e
        steps=[np.roll(y,-k*s,axis=(0,1,2)) for k in range(L)]
        a=np.max(y-steps[1])
        A=max(A,a)
        assert abs(y-np.mean(steps,axis=0)).max()<=a*L
    assert np.linalg.norm(x,axis=-1).max() < 14*32*np.sqrt(12)*L*A
    print("L",L,"max displacement over LA",round(np.linalg.norm(x,axis=-1).max()/(L*A),6))
for delta in (.0001,.001,.005):
    R=lambda z: delta*(z*z).sum(axis=1)/(1+np.sqrt(1-delta**2*(z*z).sum(axis=1)))
    z,w=rng.uniform(-3,3,size=(2,512,2))
    for t in (.1,.5,.9):
        gap=(1-t)*R(z)+t*R(w)-R((1-t)*z+t*w)
        assert gap.min()>=-1e-11 and np.all(gap<=delta*t*(1-t)*((z-w)**2).sum(axis=1)+1e-12)
    print("delta",delta,"interpolation tests passed")
