"""Exact checks on the two-mode inversion. Standard library only."""
from fractions import Fraction as F
from math import gcd, comb
from itertools import combinations
def rank(m):
    a=[list(map(F,row)) for row in m];p=0
    for c in range(len(a[0])):
        k=next((k for k in range(p,len(a)) if a[k][c]),None)
        if k is None:continue
        a[k],a[p]=a[p],a[k]
        for i in range(p+1,len(a)):
            t=a[i][c]/a[p][c]
            for j in range(c,len(a[0])):a[i][j]-=t*a[p][j]
        p+=1
    return p
vals=[F(0),F(0),F(1,9)]
for k in range(2,45):vals.append(vals[-1]*(k-F(1,3))/(k+1))
s=[(vals[2]-vals[k])/(k-2) for k in range(3,46)]
assert all(a>b>0 for a,b in zip(s,s[1:]))
print('Secant test L=3..45:', s[0], s[1], s[2], '... strictly decreasing')
count=0
for fs in combinations(range(2,14),4):
    assert rank([[F(1,j*j-1),1,j*j,j**4] for j in fs])==4
    count+=1
print('Four-column tests passed:',count)
def moment(m,n,k):
    p={(0,0):1}
    for _ in range(k):
        q={}
        for (a,b),v in p.items():
            for i,j in ((1,0),(-1,0),(0,1),(0,-1)):
                q[(a+i,b+j)]=q.get((a+i,b+j),0)+v
        p=q
    return {pair:w for pair,w in p.items() if m*pair[0]+n*pair[1]==0 and pair!=(0,0)}
for m,n in [(2,4),(3,8),(6,9),(4,12),(7,10)]:
    u,v=n//gcd(m,n),m//gcd(m,n)
    L=u+v
    assert all(not moment(m,n,k) for k in range(1,L))
    assert moment(m,n,L)=={(u,-v):comb(L,u),(-u,v):comb(L,u)}
    print((m,n),'first phase degree',L,'one-sided coefficient',comb(L,u))
