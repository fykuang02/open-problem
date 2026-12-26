from itertools import product
from random import Random
rng=Random(13377)
L=3
V=list(product(range(L),repeat=3))
def add(x,j,d=1):
    return tuple((a+d*(i==j))%L for i,a in enumerate(x))
edges=list(product(V,range(3)))
def bit(e):
    return 1<<edges.index(e)
def face(e):
    x,j=e
    a,b=(j+1)%3,(j+2)%3
    return bit((x,a))^bit((x,b))^bit((add(x,b),a))^bit((add(x,a),b))
def boundary(e,periods):
    x,j=e
    z=(1<<V.index(x))^(1<<V.index(add(x,j,-1)))
    if periods and x[j]==0: z^=1<<(len(V)+j)
    return z
def reduce(x,B):
    while x and x.bit_length() in B: x^=B[x.bit_length()]
    return x
def basis(rows):
    B={}
    for x in rows:
        x=reduce(x,B)
        if x:B[x.bit_length()]=x
    return B
def pair(x,y):
    return (x&y).bit_count()%2
def span_kernel(rows):
    B=basis(rows)
    for i in range(1,len(edges)+1):
        if i in B: continue
        v=1<<(i-1)
        for j in sorted(B):
            if pair(B[j],v): v^=1<<(j-1)
        yield v
base=len(edges)-len(basis(map(face,edges)))
assert base==len(V)-1+3
ranks=set()
for step in range(101):
    E={e for e in edges if rng.random()<step/100}
    P=[face(e) for e in edges if e not in E]
    B=basis(P)
    k=len(V)-len(basis(boundary(e,False) for e in E))
    r=len(basis(boundary(e,True) for e in E))-len(V)+k
    ranks.add(r)
    assert len(edges)-len(B)==base+len(E)-len(V)+k-r
    ker=list(span_kernel(P))
    for x,j in edges:
        z=sum(bit((add(x,j,t),j)) for t in range(L))
        for a in (z,face((x,j))):
            assert (not reduce(a,B))==all(not pair(a,v) for v in ker)
print("torus",L,"graphs",101,"winding ranks",sorted(ranks),"kernel dimension",base)
