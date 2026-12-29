"""Test exact-count thinning and insertion against full pair/background energies."""
from fractions import Fraction as F
from itertools import combinations,product
from math import comb,prod
N=5
# Finite positive kernel. New atoms can coincide, each distinct pair still counted.
x=[0,1,3,4,6]
R=range(7)
bg=[F(5,7)]*7
K=lambda i,j:F(1,1+abs(i-j))
def pair(a,b):
    return sum(a[i]*b[j]*K(i,j) for i in R for j in R)
def counts(X):
    return [X.count(j) for j in R]
def H(X):
    q=[u-v for u,v in zip(counts(X),bg)]
    return (pair(q,q)-sum(K(i,i) for i in X))/2
d=[F(v,7) for v in (-1,0,1,2,1,2,2)]
assert sum(d)==1
q=[u-v for u,v in zip(counts(x),bg)]
M=2
u=F(N-M,N)
for delta in (-1,0,1):
    m=M+delta
    h=[v*delta for v in d]
    w=[F(M,7)+z for z in h]
    assert min(w)>=0 and sum(w)==m
    support=[i for i in R if w[i]]
    actual=F(0)
    for kept in combinations(x,N-M):
        for added in product(support,repeat=m):
            prob=prod(w[i]/m for i in added)/comb(N,M)
            actual+=prob*H(kept+added)
    upper=u*u*H(x)+u*pair(q,h)+pair(h,h)/2
    corr=(u*u-F((N-M)*(N-M-1),N*(N-1)))*sum(K(i,j) for i,j in combinations(x,2))+pair(w,w)/(2*m)
    assert actual+corr==upper and actual<=upper
    print('charge',delta,'expected',actual,'upper',upper,'dropped',corr)
