"""Exact finite checks for the signed trial-state calculation."""
from itertools import product, permutations
from fractions import Fraction as F
from math import isqrt
count=0
K=[[F(1+i*j,1+abs(i-j)) for i in range(3)] for j in range(3)]
means=[sum(row)/3 for row in K]
a=sum(means)/3
g=[x-a for x in means]
H=[[K[i][j]-g[i]-g[j]-a for j in range(3)] for i in range(3)]
for r in range(2,6):
    for signs in [(1,)*j+(-1,)*(r-j) for j in range(r+1)]:
        Q=sum(signs)
        for x in product(range(3),repeat=r):
            def pair(h):
                return sum(signs[i]*signs[j]*h[x[i]][x[j]]
                           for i in range(r) for j in range(r) if i!=j)
            assert pair(K)==pair(H)+2*sum((s*Q-1)*g[y] for s,y in zip(signs,x))+(Q*Q-r)*a
            count+=1
print("signed pair identities",count)
for m in range(1,101):
    b=isqrt(m)
    J=(2*b+1)**4
    for t in (3*m+5, 10*m+11,100*m+3):
        P=t**3
        for e in (0,1,m*((t+1)**3-P)-1):
            assert 0<=e<P
            copies,left=divmod(P-e,J)
            assert copies*J*m+left*m+e*(m+1)==P*m+e
print("residual population tests",900)
for values in [(4,-1,-3,0),(2,2,-1,-3),(3,5,-7,-1),(1,-2,3,5)]:
    P=len(values)
    mu=F(sum(values),P)
    observed=sum(F(v[0]*v[1]) for v in permutations(values))/24
    expected=mu**2-sum((v-mu)**2 for v in values)/(P*(P-1))
    assert observed==expected
print("without-replacement identities",4)
