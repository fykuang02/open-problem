"""Exhaustive deterministic replay on the pinned line and finite checks."""
from itertools import product
from fractions import Fraction as Q
def simulate():
    line=(9999,-505,75,495,8995,10445,675)
    reps=[x-2000 for x in line]
    assert reps[0]==7999 and all(x%10==5 for x in reps[1:])
    assert -33000+2000+6000+502 < -4500
    # Check representative signs against both ends of every ordinary interval.
    for x in reps:
        for k in range(-6,7):
            for w in [-1,0,1]:
                for level in (-4500,4500):
                    for H in range(-20000,2001,10):
                        v=x+1000*k+w*502+H-level
                        assert v!=0
                        for e in (0,5):
                            for y in ((8000-e,8000) if x==7999 else (x-5+e,x+5-e)):
                                assert v*(y+1000*k+w*(500+e)+H-level)>=0
    a,b=[-1]*9,[-1]*9
    def pair():
        return tuple(''.join('-0+'[x+1] for x in c[1:-1]) for c in (a,b))
    for j in range(2501):
        delta=10*(j-2200 if j<=2200 else 2200-j if j<=2350 else j-2500)
        seen={}
        while pair() not in seen:
            before=pair()
            seen[before]=len(seen)
            for x,y,fac in ((a,b,502),(b,a,-502)):
                for i,d in enumerate(line,1):
                    field=d+delta-4000+1000*(x[i-1]+x[i+1])+fac*y[i]
                    x[i]=int(field>4500)-int(field< -4500)
            if pair()==before:
                assert j<2500
                break
        else:
            assert j==2500 and seen[pair()]==0 and len(seen)==2
            assert list(seen)==[('0--0++0','+000++0'),('+--0++0','0000++0')]
            print("2500 cycle",list(seen))
            return
        if j in (2200,2350,2499):
            print(j,"settled",pair())
    raise AssertionError("no cycle")
simulate()
# Small independent check of the k=2 formula: on a 7-cycle an event is
# an occupied site with either neighbor vacant. Marginals are z-z^3.
n=7
for k in (1,2):
    # Direct second-order expansion by subsets of k marked sites.
    from math import comb
    def sub(events):
        return sum((-1)**(k-sum(x))*comb(n-sum(x),k-sum(x))*events(x)
                   for x in product((0,1),repeat=n) if sum(x)<=k)
    def X(x,i):
        return x[i]*(1-x[(i+1)%n]*x[i-1])
    u=sub(lambda x: int(not any(X(x,i) for i in range(n))))
    v=-sum(sub(lambda x:X(x,i)) for i in range(n))
    if k==1:
        assert u==v==-n
    else:
        v-=Q(n,2)
        v+=sum(sub(lambda x:X(x,i)*X(x,j))-1 for i in range(n) for j in range(i))
        assert u-Q(n*n,2)==v
print("Order-two connected coefficient",v)
