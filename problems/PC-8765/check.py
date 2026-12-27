"""Integer-cost checks at epsilon=1/3, D=2. All costs multiplied by 3."""
from heapq import heappop, heappush
from itertools import product
from random import Random

rng=Random(8765)

def run(m,w):
    def edge(a,b):
        return w[tuple(sorted((a,b)))]
    # Nearest-neighbor geodesic search in the full step-cap region.
    d={(0,0):0}
    queue=[(0,(0,0))]
    while queue:
        price,a=heappop(queue)
        if d[a]!=price:
            continue
        x,y=a
        for u,v in [(1,0),(0,1),(-1,0),(0,-1)]:
            b=(x+u,y+v)
            if abs(b[0])+abs(b[1])>2*m:
                continue
            c=price+edge(a,b)
            if c<d.get(b,10**6):
                d[b]=c
                heappush(queue,(c,b))
    exact=d[m,0]
    assert exact<=4*m
    # Dynamic programming over row changes.
    def directed(c):
        old={0:0}
        for j in range(m):
            new={}
            for i in range(-2*m,2*m+1):
                new[i]=edge((j,i),(j+1,i))+min(t+c*abs(i-k) for k,t in old.items())
            old=new
        return min(t+c*abs(i) for i,t in old.items())
    assert directed(2)<=exact<=directed(4)
    return exact

def edges(m):
    for x in range(-2*m,2*m+1):
        for y in range(-2*m,2*m+1):
            for u,v in [(1,0),(0,1)]:
                yield ((x,y),(x+u,y+v))
for m in (2,4,8,12):
    vals=[]
    for j in range(32):
        w={e:rng.choice((2,4)) for e in edges(m)}
        vals.append(run(m,w))
    print("m",m,"integer costs checksum",sum(vals))

for m in range(1,4):
    for q in range(1,4):
        R=2*q*m
        vals=range(-R,R+1)
        count=sum(sum(map(abs,t))<=R for t in product(vals,repeat=q))
        assert count<=(2*2.71*(2*m+1))**q
print("height list bounds",9)
