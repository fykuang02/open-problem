"""Check raw Taylor derivatives of the determinant by spin enumeration."""
from itertools import product
from math import comb
edges=[(0,1),(1,2),(2,3),(3,0)]
z=[[0]*17 for _ in range(4)]
for s in product((-1,1),repeat=4):
    w=2**sum(s[i]==s[j] for i,j in edges)
    for j,S in enumerate((1,s[0]*s[1],s[2]*s[3],s[0]*s[1]*s[2]*s[3])):
        for k in range(17): z[j][k]+=w*S*sum(s)**k
for k in range(17):
    d=sum(comb(k,i)*(z[3][i]*z[0][k-i]-z[1][i]*z[2][k-i]) for i in range(k+1))
    assert d>=0 and (k%2==0 or d==0)
    if k%2==0: print(k,d)
