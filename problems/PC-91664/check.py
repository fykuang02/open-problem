"""Integrate all horizontal endpoint orders at a fixed number of stretches."""
from fractions import Fraction as Q
from itertools import permutations,product
from math import prod

def integrals(m):
    # Ordered pairs of nonconsecutive rods that would intersect on one row
    mass={}
    for a in permutations(range(m+1)):
        intervals=[sorted(pair) for pair in zip(a,a[1:])]
        key=tuple((i,j) for i,(l,u) in enumerate(intervals)
                  for j,(v,w) in enumerate(intervals)
                  if i+1<j and (j-i)%2==0 and l<=w and v<=u)
        counts=[sum(l<=t<u for l,u in intervals) for t in range(m)]
        mass[key]=mass.get(key,0)+Q(1,prod(counts))
    assert sum(mass.values())==2**m
    C=B=Q(0)
    for jumps in product((-1,1),repeat=m-1):
        y=[0]
        for d in jumps: y.append(y[-1]+d)
        mass_y=sum(w for key,w in mass.items() if all(y[i]!=y[j] for i,j in key))
        C+=mass_y
        if min(y)==y[0] and max(y)==y[-1]:
            B+=mass_y
    return B,C

for m in range(1,7):
    B,C=integrals(m)
    print("stretches",m,"bridge",B,"all",C)
assert C==Q(3973,6)
a=Q(3314,1000)
c=Q(229,100)
d=Q(3475,1000)
t=Q(7,250)
assert 2*C<a**6 and a*t<3
assert a+a*a*t/(2*(1-a*t/3))<d
u=1+c*t
assert Q(4,9)*u*c*((u*c)**2-1)*((c-1)*u-1)<2
N=100000
assert 2800==t*N
def endpoints(j):
    return 1+c*j/N,1+d*(j+1)/N
for j in range(2800):
    lower,upper=endpoints(j)
    assert lower<=upper and upper-lower<Q(1,30)
print("last cell",lower,upper,"max width",upper-lower)
