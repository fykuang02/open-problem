from itertools import product
import numpy as np
from collections import Counter
# Highest weight for partition (4,1,1), i.e. the symmetric-three irrep.
N=6
basis=[w for w in product(range(3),repeat=N) if Counter(w)=={0:4,1:1,2:1}]
rows={}
for j,w in enumerate(basis):
    for k,x in enumerate(w):
        if x:
            y=w[:k]+(x-1,)+w[k+1:]
            rows.setdefault(y,np.zeros(len(basis)))[j]+=1
U,S,V=np.linalg.svd(np.array(list(rows.values())),full_matrices=True)
Q=V[np.count_nonzero(S>1e-9):].T
assert Q.shape==(30,10)
def swap(a,b):
    P=np.zeros((30,30))
    for j,w in enumerate(basis):
        y=list(w)
        y[a],y[b]=y[b],y[a]
        P[basis.index(tuple(y)),j]=1
    return P
def phi(A):
    return np.trace(Q.T@A@Q)/10
P=swap(0,1)
eye=np.eye(30)
def operator(i,j):
    return np.diag([float(w[i]==w[j]) for w in basis])-(eye+swap(i,j))/4
for i in range(6):
    for j in range(i):
        assert abs(phi(operator(i,j))-3*2/(2*N*(N-1)))<1e-12
B=operator(2,3)
T=sum(operator(i,j) for i in range(N) for j in range(i))/15
assert abs(phi(P@T)-phi(P)*phi(B))<1e-12
diffs=[phi(P@(operator(i,j)-B)) for i in range(N) for j in range(i)]
assert abs(sum(diffs)/15+phi(P@B)-phi(P)*phi(B))<1e-12
print("multiplicity",Q.shape[1],"27 mean",round(phi(B),8),"all 15 bonds")
print("disjoint covariance",round(phi(P@B)-phi(P)*phi(B),8),"matches overlap correction")
