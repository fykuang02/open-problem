"""Check boundary pairing, cost, contour mergers and Peierls constants."""
from math import log,exp
from itertools import combinations

M=100000

def pair(n,walls):
    markers=[0]+sorted(walls)+[n]
    result=[]
    while len(markers)>2:
        i=min(range(len(markers)-1),key=lambda i:markers[i+1]-markers[i])
        a,b=markers[i:i+2]
        result.append((a,b))
        markers=[s for s in markers if s not in (a,b) or s in (0,n)]
    return result

def ends(n,C):
    return {v for t in C for v in t if v not in (0,n)}

def flip(C):
    f=set()
    for a,b in C:
        f.symmetric_difference_update(range(a+1,b+1))
    return f

def cost(n,F):
    return sum((x-y)**(-2) for x in F for y in range(1,n+1) if y not in F)

def W(C):return sum(1+log(b-a) for a,b in C)
def mass(C):return sum(b-a for a,b in C)

def contours(n,Ts):
    groups=[[t] for t in Ts]
    while True:
        for a,b in combinations(groups,2):
            gap=min(abs(x-y) for x in ends(n,a) for y in ends(n,b))
            if gap<=M*min(mass(a),mass(b))**2:
                groups.remove(a)
                groups.remove(b)
                groups.append(a+b)
                break
        else:return groups

count=0
for n in range(2,13):
    for mask in range(1,2**(n-1)):
        walls={a for a in range(1,n) if mask>>(a-1)&1}
        Ts=pair(n,walls)
        assert ends(n,Ts)==walls
        for k in range(1,len(Ts)+1):
            for C in combinations(Ts,k):
                F=flip(C)
                assert {i for i in range(1,n) if (i in F)!=(i+1 in F)}==ends(n,C)
                assert 3*cost(n,F)>=W(C)-1.e-10
                count+=1
        for C in contours(n,Ts):
            e=sorted(ends(n,C))
            assert sum(log(b-a) for a,b in zip(e,e[1:]))<=20*W(C)
print("all subfamily checks, sizes 2..12",count)

# A boundary interval, two interior groups and a second free-end interval.
# All flip sets are disjoint here, so interference is obtained by a finite
# sum over their sites without looping over long stretches of identical spins.
n=20000000
Ts=pair(n,[2,1000000,1000003,1000010,1000011,13000000,13000004,n-1])
Cs=contours(n,Ts)
assert len(Cs)==4
for c in Cs:
    f=flip(c)
    u=set().union(*(flip(d) for d in Cs if d!=c))
    assert f.isdisjoint(u)
    for a in ends(n,c):
        small=set().union(*(flip(d) for d in Cs if mass(d)<mass(c)))
        for r in {abs(x-a) for x in small}:
            assert sum(abs(x-a)<=r for x in small)*M<=24*r
    bad=sum((x-y)**(-2) for x in f for y in u)
    assert bad<=1154*W(c)/M
print("separated contour masses",sorted(map(mass,Cs)))
assert 3*1154/M<=1/18
assert 5+log(M)+4*log(2)<20
p=exp(98-400/3)/(1-exp(49-400/3))
print("union bound at beta=20",format(p,'.7g'))
assert p<1/8
