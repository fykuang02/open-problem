"""Combinatorial diagnostics for square tiles with fixed pi flux."""
from itertools import product
from collections import defaultdict

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def tile(n):
    return set(product(range(0,2*n+1,2),repeat=2))|set(product(range(1,2*n,2),repeat=2))

def period(n):
    v=(2*n+1,1)
    w=(-1,2*n+1)
    def det(a,b):return a[0]*b[1]-b[0]*a[1]
    den=det(v,w)
    S=tile(n)
    residues={(det(u,w)%den,det(v,u)%den) for u in S}
    assert len(residues)==len(S)==den//2
    for k in range(0,2*n+1,2):
        for u,x,d in [((2*n,k),(0,k),v),((k,2*n),(k,0),w)]:
            assert u in S and x in S
            y=add(x,d)
            assert abs(y[0]-u[0])==abs(y[1]-u[1])==1

def route(n,h):
    for marks in product(range(2),repeat=n):
        b=[i for i in range(n) if marks[i]]
        c=[i+h*((z-i+h-1)//h) for i,z in enumerate(b)]
        occ=set(b)
        for r in range(h):
            old=[r+min(z+r,u) for u,z in zip(c,b)]
            new=[r+1+min(z+r+1,u) for u,z in zip(c,b)]
            assert occ==set(range(r))|set(old)
            mapping=[(i,i+1) for i in range(r)]+list(zip(old,new))
            assert all(y-x in (1,2) for x,y in mapping)
            occ={0}|{y for x,y in mapping}
            assert len(occ)==len(b)+r+1 and max(occ)<n+2*r+2
        assert occ==set(range(h))|{h+x for x in c}

def signs(n):
    S=tile(n)
    centers=sorted(v for v in S if v[0]%2)
    def sign(a,b):
        # Map doubled coordinates to integer square lattice.
        x,y=(a[0]+a[1])//2,(a[0]-a[1])//2
        X,Y=(b[0]+b[1])//2,(b[0]-b[1])//2
        assert abs(x-X)+abs(y-Y)==1
        return -1 if x==X and x%2 else 1
    adj=[[add(u,d) for d in product((-1,1),repeat=2)] for u in centers]
    values=defaultdict(set)
    count=0
    def visit(bag,s):
        nonlocal count
        j=len(bag)
        if j==len(centers):
            holes=frozenset(S-set(centers)-set(bag))
            if any(x not in (0,2*n) and y not in (0,2*n) for x,y in holes):return
            assert len(holes)==2*n+1
            values[holes].add(s)
            count+=1
            return
        for a in adj[j]:
            if a not in bag:
                visit(bag+[a],s*sign(centers[j],a)*(-1)**sum(v>a for v in bag))
    visit([],1)
    assert len(values)>0 and max(map(len,values.values()))==1
    print('side feasible_sets matched_terms',n,len(values),count)
for n in range(1,41):period(n)
for n in range(1,11):
    for h in range(1,n+1):route(n,h)
print("tile index and seam offsets through side 40, all perimeter side patterns through 10")
for n in range(1,4):signs(n)
