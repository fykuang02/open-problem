"""Exact static residual-variance tests by independent permutation contractions."""
from fractions import Fraction as Q
from itertools import combinations,permutations

p=(Q(1,2),Q(1,3),Q(1,6))
u=sum(x*x for x in p)
w=sum(x**3 for x in p)
def moment(n,edges):
    a=list(range(n))
    for i,j in edges:a[i],a[j]=a[j],a[i]
    val=Q(1)
    seen=set()
    for i in range(n):
        if i in seen:continue
        l=0
        while i not in seen:
            l+=1
            seen.add(i)
            i=a[i]
        val*=sum(x**l for x in p)
    return val
for n in [5,6,7,9]:
    J,K=Q(1),Q(3,7)
    edges=list(combinations(range(n),2))
    b={}
    for i,j in edges:
        d=min(j-i,n+i-j)
        b[i,j]={1:J,2:K}.get(d,0)-2*(J+K)/(n-1)
    calc=sum(b[e]*b[f]*moment(n,[e,f]) for e in edges for f in edges)/n
    theory=(1+u*u-2*w)*(J**2+K**2-2*(J+K)**2/(n-1))
    assert calc==theory
    print("N",n,"polarized residual variance per site",calc)
print("limiting residual variance",(1+u*u-2*w)*(J**2+K**2))
for n in range(4,9):
    a=[Q(2*i-n,2*n) for i in range(n)]
    pairs=list(permutations(range(n),2))
    vals=[a[i]**2*a[j] for i,j in pairs]
    mean=sum(vals)/len(vals)
    dis=[];over=[]
    for u1,t in zip(pairs,vals):
        for u2,v in zip(pairs,vals):
            (over if set(u1)&set(u2) else dis).append(t*v)
    diff=sum(dis)/len(dis)-mean**2
    assert diff==Q(len(over),len(pairs)**2)*(sum(dis)/len(dis)-sum(over)/len(over))
print("five exact collision tests passed")
