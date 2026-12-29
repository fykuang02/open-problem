"""Exact checks on all simple graphs of orders one to five."""
from itertools import combinations,permutations
from math import prod
from fractions import Fraction as Q

def poly(n,edges):
    a=[0]*(n+1)
    for mask in range(1<<len(edges)):
        part=list(range(n))
        for i,(u,v) in enumerate(edges):
            if mask>>i&1:
                a0,b0=part[u],part[v]
                part=[b0 if x==a0 else x for x in part]
        a[len(set(part))]+=(-1)**mask.bit_count()
    return a
def strip(a):
    z=0
    for j in range(len(a)-1):
        while len(a)>1:
            b=[a[-1]]
            for c in a[-2:0:-1]:b.append(c+j*b[-1])
            if a[0]+j*b[-1]:break
            z+=1
            a=b[::-1]
    return z
count=0
for n in range(1,6):
    edges=list(combinations(range(n),2))
    for mask in range(1<<len(edges)):
        E={e for i,e in enumerate(edges) if mask>>i&1}
        a=poly(n,list(E))
        orientations={tuple(p[u]<p[v] for u,v in sorted(E)) for p in permutations(range(n))}
        A=sum((-1)**(n-i)*v for i,v in enumerate(a))
        assert A==len(orientations)
        assert A>=prod(1+sum((j,i) in E for j in range(i)) for i in range(n))
        m=len(E)
        T=sum(all(e in E for e in combinations(S,2)) for S in combinations(range(n),3))
        assert m*m-2*(a[n-2] if n>=2 else 0)==m+2*T
        chi=next(j for j in range(1,n+1) if sum(v*j**i for i,v in enumerate(a)))
        R=2*n
        assert A*Q(R,chi)**strip(a)<=prod(R+j for j in range(n))
        count+=1
print('graphs',count)
print('orientation count, insertion bound, second moment, linear-factor bound PASS')
