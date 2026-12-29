"""Exact event-level validation on four bonds, all neighbor wirings."""
from fractions import Fraction as Q
from math import prod

def partitions(n):
    if n==0:
        yield ()
        return
    for p in partitions(n-1):
        for v in range(max(p,default=-1)+2):
            yield p+(v,)
def bern(p,w):
    return prod(a if w>>i&1 else 1-a for i,a in enumerate(p))
def law(p,q,bound,star):
    v=bound+(-1,) if star else bound
    weight=[]
    for w in range(16):
        parts=list(v)
        for i in range(4):
            if w>>i&1:
                a,b=parts[i],parts[4 if star else (i+1)%4]
                parts=[b if c==a else c for c in parts]
        weight.append(bern(p,w)*q**len(set(parts)))
    return [a/sum(weight) for a in weight]
def events():
    for code in range(1<<16):
        if all(not (code>>w&1) or all(code>>(w|1<<i)&1 for i in range(4)) for w in range(16)):
            yield [w for w in range(16) if code>>w&1]
up=list(events())
assert len(up)==168
q=Q(1,2)
x=(Q(3,5),Q(403,1000))*2
c=(Q(1),Q(101,100))*2
assert prod(c)*(1-(1-q)*prod(x))<=1
upper=[1-ci*(1-a) for ci,a in zip(c,x)]
lower=[1-a for a in upper]
p=[q*a/(1-a+q*a) for a in x]
t=[1-a for a in x]
assert sum(x[:2])>1>sum(upper[:2])
assert sum(t[:2])<1<sum(lower[:2])
checks=0
for b in partitions(4):
    for star in [True,False]:
        f=law(t if star else p,q,b,star)
        independent=[bern(lower if star else upper,w) for w in range(16)]
        for evt in up:
            diff=sum(f[w]-independent[w] for w in evt)
            assert diff>=0 if star else diff<=0
            checks+=1
print('q',q,'subcritical input',*p[:2],'upper product',*upper[:2])
print('q',q,'supercritical input',*t[:2],'lower product',*lower[:2])
print('event comparisons',checks,'PASS')
