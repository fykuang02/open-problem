"""Exact small-ring enumeration of seed geometry and subsequent influence."""
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache

L,N,R=15,5,5
def dist(x,y):
    return min((x-y)%L,(y-x)%L)
def allowed(x):
    return all(dist(a,b)>1 for a,b in combinations(x,2))
def near(x,i):
    return frozenset(j for j,v in enumerate(x) if 0<dist(v,x[i])<=3)

@lru_cache(None)
def moves(x,a):
    ids=sorted((i for i in range(len(x)) if (x[i]-a)%L<R),key=lambda i:(x[i]-a)%L)
    out=[]
    for c in combinations(range(R),len(ids)):
        y=list(x)
        for i,t in zip(ids,c):
            y[i]=(a+t)%L
        if allowed(y):
            out.append(tuple(y))
    assert x in out
    return out

def loss(x,y):
    lost={i for i in range(len(x)) if near(x,i) and near(x,i).isdisjoint(near(y,i))}
    # For the diameter threshold 2, every nonsingleton qualifies.
    extended={i for i in lost if not near(x,i).isdisjoint(lost)}
    return len(lost),len(extended)

@lru_cache(None)
def flux(x,y):
    f,e=loss(x,y)
    g,h=loss(y,x)
    q=F(e+h,f+g) if f+g else F(0)
    return f,e,q

X=[x for x in combinations(range(L),N) if allowed(x)]
base=[]
for x in X:
    m=moves(x,0)
    for y in m:
        f,e,q=flux(x,y)
        if f:
            base.append((x,y,f,e,q,F(1,len(X)*len(m))))
mass=sum(z*f for x,y,f,e,q,z in base)
p=sum(z*e for x,y,f,e,q,z in base)/mass
v=sum(z*f*(q-p)**2 for x,y,f,e,q,z in base)/mass
assert v>0
print('states, mark flux per block, large-cluster probability, variance',len(X),mass,p,v)

@lru_cache(None)
def derivative(x):
    if 8 not in x:
        return F(0)
    i=x.index(8)
    old=near(x,i)
    if not old:
        return F(0)
    d=0
    for a in range(L):
        out=moves(x,a)
        d+=F(sum(old.isdisjoint(near(y,i)) for y in out),len(out))
    return d

for sign in (-1,0,1):
    m=P=impact=0
    for x,y,f,e,q,z in base:
        rate=1+F(sign,2)*(q-p)
        m+=z*rate*f
        P+=z*rate*e
        impact+=z*rate*f*(derivative(y)-derivative(x))
    assert m==mass and P/m==p+F(sign,2)*v
    print('gate, marked fraction coefficient, probability, remote derivative under common continuation',sign,m*L/N,P/m,impact/m)

    if not sign:
        assert impact/m==-F(256,8853)

# Infinite hard-core equilibrium at density 1/3. Retain [-6,10], shifted by 7.
# Keep a padding gap to avoid artificial periodic neighbors.
L=25
moves.cache_clear()
flux.cache_clear()
def configs(x,i,last,w):
    if i==18:
        yield x,w
    else:
        prob=F(1,3) if i==1 else F(0) if last else F(1,2)
        yield from configs(x,i+1,False,w*(1-prob))
        if prob:
            yield from configs(x+(i,),i+1,True,w*prob)
norm=m=ev=m2=m1=0
for x,w in configs((),1,False,F(1)):
    norm+=w
    out=moves(x,7)
    wt=w/len(out)
    for y in out:
        f,e,q=flux(x,y)
        m+=wt*f
        ev+=wt*e
        m1+=wt*f*q
        m2+=wt*f*q*q
assert norm==1 and ev==m1
p=ev/m
v=m2/m-p*p
assert v>0
print('infinite equilibrium, mark rate per particle, probability, variance',3*m,p,v)
for sign in (-1,1):
    print('infinite gated probability',sign,p+sign*v/2)
