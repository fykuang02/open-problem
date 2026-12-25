"""Rational checks of the averaged gate and the split path description."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict

def weights(q,p):
    u=1-p/F(q+1)
    v=p*q/F(q+1)
    c=F(q,q*q+1)
    A=u*u+2*c*u*v
    B=v*v+2*c*u*v
    C=u*v+c*(u*u+v*v)
    return A,B,C

def direct(q,p,a,b):
    # Tr(D F^j)=q^2 for j=0,1, with D=q sum |ii><ii|.
    def trace(i,j):
        return (1-p)*q**(2-(i!=j))+p*q*q
    t0=trace(a,0)*trace(b,0)
    t1=trace(a,1)*trace(b,1)
    return ((t0-t1/F(q*q))/(q**4-1),(t1-t0/F(q*q))/(q**4-1))

def labels(q,p,h):
    A,B,C=weights(q,p)
    k=2*h+1
    law={(0,)*k+(1,)*k:F(1)}
    for r in range(h):
        nxt=defaultdict(F)
        for seq,weight in law.items():
            n=len(seq)//2
            for dst in product((0,1),repeat=n):
                term=weight
                for x,d in enumerate(dst):
                    i,j=seq[2*x:2*x+2]
                    term*=C if i!=j else A if i==d else B
                nxt[tuple(u for d in dst for u in (d,d))[1:-1]]+=term
        law=nxt
    return sum(law.values())

def legs(q,p,h):
    A,B,C=weights(q,p)
    k=2*h+1
    law={(1<<h):F(1)}
    for r in range(h):
        nxt=defaultdict(F)
        for walls,weight in law.items():
            # At each gate left/right half-edges realize the choices below.
            tmp={0:weight}
            for x in range(k-r):
                opts=[(1,C),(2,C)] if (walls>>x)&1 else [(0,A),(3,B)]
                fresh=defaultdict(F)
                for mask,mass in tmp.items():
                    for val,wt in opts:
                        fresh[mask^(val<<x)]+=mass*wt
                tmp=fresh
            for s,mass in tmp.items():
                nxt[(s>>1)&((1<<(k-r-1))-1)]+=mass
        law=nxt
    return sum(law.values())

def return_mass(q,n):
    c=F(q,q*q+1)
    law={1:F(1)}
    mass=0
    for _ in range(n):
        nxt=defaultdict(F)
        for gap,w in law.items():
            for inc in (-1,0,0,1):
                nxt[gap+inc]+=w*c*c
        mass+=nxt.pop(0,0)
        law=nxt
    assert mass<=F(1,q*q)<=mass+sum(law.values())
    return mass

for q in (2,3,7):
    for p in (F(0),F(1,256),F(1,7),F(1)):
        A,B,C=weights(q,p)
        assert direct(q,p,0,0)==(A,B)
        assert direct(q,p,0,1)==(C,C)
        assert direct(q,p,1,1)==(B,A)
    for h in range(1,4):
        for p in (F(0),F(1,64)):
            val=legs(q,p,h)
            assert val==labels(q,p,h)
            if not p:assert val==(2*F(q,q*q+1))**h
    # Exact polynomial cancellation of the linear term in A+B/q^2.
    def f(p):
        A,B,_=weights(q,p)
        return A+B/F(q*q)
    assert f(F(1))==f(F(-1))
    print('q',q,'gate and path checks OK, return through 64 steps',
          format(float(return_mass(q,64)),'.12f'),'limit',F(1,q*q))
for h in range(1,101):
    rows=[set(range(r-2*h,2*h-r+1,2)) for r in range(h)]
    n=sum(map(len,rows))
    ends=[(r+1,x+d) for r,row in enumerate(rows) for x in row for d in [-1,1]
          if r==h-1 or x+d not in rows[r+1]]
    assert n<=3*h*h and len(ends)==4*h+2
    assert min(max(r,abs(x)) for r,x in ends)>=h
print('exiting legs and gate counts checked through h=100')
