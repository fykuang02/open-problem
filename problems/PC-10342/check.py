from fractions import Fraction as Q
from itertools import product

def det(sites):
    a=[[Q(i==j)-Q(abs(i[0]-j[0])+abs(i[1]-j[1])==1,4) for i in sites] for j in sites]
    value=1
    for j,row in enumerate(a):
        value*=row[j]
        for i in range(j+1,len(a)):
            fac=a[i][j]/row[j]
            a[i]=[u-fac*v for u,v in zip(a[i],row)]
    return value

for n in (2,3,4):
    host=list(product(range(n),repeat=2))
    left=[x for x in host if x[0]<n//2]
    right=[x for x in host if x not in left]
    penalty=det(left)*det(right)/det(host)
    assert penalty>1
    print("side, transfer factor",n,penalty)
# Exact fixed-exponent comparisons used for absorbing the transfer cost.
for d in range(2,10):
    for q in range(3,21):
        K=(d+1)*q+1
        assert K-d*q==q+1 and Q(q,2)>1
        assert 1+Q(q,2)<K
