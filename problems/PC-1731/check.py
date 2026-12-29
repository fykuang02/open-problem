"""Exhaustive finite test of marked-history identities, with forced discards."""
from itertools import product
import numpy as np

h=[np.diag([.3,0.,0.]),np.array([[0.,1.,0.],[1.,0.,0.],[0.,0.,0.]]),
   np.array([[0.,0.,0.],[0.,0.,1.],[0.,1.,0.]])]
# Single-particle sector of a 3-site number-conserving chain
supp=[{0},{0,1},{1,2}]
M=3
tau=.031
def propagator(S):
    H=sum((h[i] for i in S),np.zeros((3,3)))
    v,W=np.linalg.eigh(H)
    return (W*np.exp(-tau*v))@W.T
def subsets(S):
    T=list(S)
    for bits in product([0,1],repeat=len(T)):
        yield frozenset(x for x,b in zip(T,bits) if b)
terms=frozenset(range(3))
W={S:sum((-1)**(len(S)-len(T))*propagator(T) for T in subsets(S))
   for S in subsets(terms)}
def sites(C):
    return set().union(*(supp[i] for i in C))
def comps(S):
    if S=={0,2}:
        return [frozenset({0}),frozenset({2})]
    return [S] if S else []
def labels(S):
    return [(x,1 if len(S)==1 else 2) for x in sites(S)]
def over(T):
    counts={}
    for _,C in T:
        for pair in labels(C):
            counts[pair]=counts.get(pair,0)+1
    return {pair for pair,k in counts.items() if k>=(2 if pair[1]==1 else 1)}
def value(T,complete):
    A=np.eye(3)
    for r in range(M):
        active=[C for j,C in T if j==r]
        covered=set()
        for C in active:
            covered.update(sites(C))
            A=A@W[C]
        if complete:
            A=A@propagator({i for i in terms if not (supp[i]&covered)})
    return A
full=np.linalg.matrix_power(propagator(terms),M)
direct=np.zeros_like(full)
omitted=np.zeros_like(full)
inverted=np.zeros_like(full)
count=0
for sequence in product(W,repeat=M):
    T=frozenset((j,C) for j,S in enumerate(sequence) for C in comps(S))
    exact=value(T,False)
    direct+=exact
    if over(T):
        omitted+=exact
    c=sum((-1)**(len(T)-len(J))*bool(over(J)) for J in subsets(T))
    if c:
        count+=1
        assert all(set(labels(C))&over(T) for _,C in T)
        inverted+=c*value(T,True)
assert count>0 and np.linalg.norm(omitted)>1e-6
assert np.linalg.norm(full-direct)<1e-12
assert np.linalg.norm(inverted-omitted)<1e-12
print("histories",len(W)**M,"nonzero inversion coefficients",count)
print("forced omitted Hilbert-Schmidt norm %.8f"%np.linalg.norm(omitted))
print("expansion, support criterion and inversion passed")
