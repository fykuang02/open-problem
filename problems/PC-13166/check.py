"""Exact finite Potts checks for boundary support and balanced pair pins."""
from fractions import Fraction as F
from itertools import product
from math import prod, factorial

def alloc(q,cuts):
    # Unit bins for eight exterior bonds. Each label has a contiguous arc.
    weights=[]
    for k in range(8):
        w=[max(0,min(k+1,v)-max(k,u)) for u,v in zip(cuts,cuts[1:])]
        assert sum(w)==1
        weights.append(w)
    return weights

def marginal(labels):
    # 2x2 box, Boltzmann factor 3, center observable taken at vertex 0
    c=[0]*3
    for s in product(range(3),repeat=4):
        n=sum(s[k]==s[(k+1)%4] for k in range(4))
        n+=sum(s[i//2]==j for i,j in enumerate(labels))
        c[s[0]]+=3**n
    return [F(x,sum(c)) for x in c]
for j in range(10):
    a=F(8*j,9)
    w=alloc(3,[0,a,a,8])
    assert sum(max(v)<1 for v in w)<=2
    for labels in product(*[[i for i,x in enumerate(v) if x] for v in w]):
        c=marginal(labels)
        assert all(c[i]<=F(1,3) for i in set(range(3))-set(labels))
print("2x2 exterior interpolation and missing-color checks passed")
for q in (3,4,5):
    # Two interacting test sites coupled to preferred exterior color i
    def bias(i):
        wt={(a,b):F(3)**((a==b)+(a==i)+(b==i)) for a,b in product(range(q),repeat=2)}
        z=sum(wt.values())
        return wt[0,0]*z/sum(v for (a,b),v in wt.items() if a==0)**2
    r=[bias(i) for i in range(q)]
    assert len(set(r))>1
    # A transposition on a nonsymmetric pair of entries gives a root vector
    for i,j in [(0,1),(0,q-1)]:
        assert r[i]!=r[j]
        other=prod(x**(factorial(q-1)) for x in r)
        assert other/r[i]*r[j]!=other
    print("colors",q,"relative two-pin weights",str(r[0]),str(r[1]))
