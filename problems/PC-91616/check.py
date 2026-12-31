from fractions import Fraction as F
from math import comb
from functools import cache
def parts(n, bound):
    if not n:
        yield ()
    for k in range(min(n,bound),0,-1):
        for a in parts(n-k,k):
            yield (k,)+a
def val(a):
    n=sum(a)
    return F(comb(n,2)-sum(j-i for i,s in enumerate(a) for j in range(s)), n-1)
@cache
def maxsub(a):
    h=val(a)
    if sum(a)>2:
        for i,k in enumerate(a):
            if i+1==len(a) or k>a[i+1]:
                b=a[:i]+(k-1,)+a[i+1:]
                h=max(h,maxsub(tuple(t for t in b if t)))
    return h
count=0
for n in range(4,26):
    for a in parts(n,n):
        if len(a)>1 and a[1]>=2:
            assert val(a)==maxsub(a)
            count+=1
print("Nonhook shapes through size 25",count)
assert val((2,1))<val((1,1))
for q in (2,3,5,7):
    n=q*q+q+1
    s=q+1
    lines=[{q*x+(a*x+b)%q for x in range(q)}|{q*q+a} for a in range(q) for b in range(q)]
    lines+=[set(range(q*x,q*x+q))|{n-1} for x in range(q)]
    lines+=[set(range(q*q,n))]
    assert len(lines)==n and all(len(a)==s for a in lines)
    assert all(sum(i in B and j in B for B in lines)==1 for i in range(n) for j in range(i))
    eta=F(n-s,n*(s-1))
    assert n*(1+eta)/s==F(n-1,s-1)
    print("Order",q,"permitted excess",eta)
