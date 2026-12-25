"""Test physical marginals directly in the configuration basis."""
from itertools import product, combinations
import numpy as np
from collections import Counter, defaultdict
for p in [13,17,31,101]:
    x=np.arange(1,p)
    M=4*((p-1)//6)
    U=np.sin(np.pi*np.outer(x,x)/p)*np.sqrt(2/p)
    e=2*np.cos(np.pi*x/p)
    counts=Counter(round(a-b,11) for a in e for b in e if a!=b)
    assert max(counts.values())<=2
    B=U[:M].T@U[:M]
    D=(U*np.diag(B))@U.T
    print("p",p,"max gap multiplicity",max(counts.values()),"dephased error %.6f"%np.max(abs(D-np.eye(p-1)*M/p)))
b=2
L=10
M=8
seeds=list(product((1,2),repeat=b))
words=[s*2+tuple(3-v for v in s)*2 for s in seeds]
assert all(w.count(1)==w.count(2) for w in words)
rng=np.random.default_rng(28)
configs=list(combinations(range(L),M))
amp=rng.normal(size=len(configs))+1j*rng.normal(size=len(configs))
amp/=np.linalg.norm(amp)
def index(x,base):
    return sum(z*base**j for j,z in enumerate(x))
for k in range(L-b+1):
    def trace(psi,alphabet):
        group=defaultdict(lambda:np.zeros(alphabet**b,complex))
        for x,c in psi:
            group[x[:k]+x[k+b:]][index(x[k:k+b],alphabet)]+=c
        return sum(np.outer(z,z.conj()) for z in group.values())
    def state(with_words):
        for conf,a in zip(configs,amp):
            for w in (words if with_words else [(1,)*M]):
                x=[0]*L
                for i,v in zip(conf,w): x[i]=v
                yield tuple(x),a/2 if with_words else a
    actual=trace(state(True),3)
    source=trace(state(False),2)
    lifted=np.zeros_like(actual)
    for x in product(range(3),repeat=b):
        for y in product(range(3),repeat=b):
            wx,wy=[tuple(t for t in z if t) for z in (x,y)]
            if wx!=wy: continue
            i,j=[index([int(t>0) for t in z],2) for z in (x,y)]
            lifted[index(x,3),index(y,3)]=source[i,j]/2**len(wx)
    assert np.max(abs(lifted-actual))<1e-12
print("All nine word-channel tests passed with complex position coherences")
