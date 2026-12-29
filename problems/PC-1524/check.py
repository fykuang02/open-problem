"""Exact checks of the counting and path bounds."""
from itertools import product

def grid(side):
    V = [(i,j) for i in range(side) for j in range(side)]
    E = [(x,y) for x in V for y in ((x[0]+1,x[1]),(x[0],x[1]+1)) if y in set(V)]
    return V,E
for l in (2,3):
    V,E = grid(l)
    gauges = set()
    for z in product([-1,1],repeat=len(V)):
        x = dict(zip(V,z))
        gauges.add(tuple(x[u]*x[v] for u,v in E))
    assert len(gauges)==2**(l*l-1)
    assert len(E)-l*l+1==(l-1)**2
    print('side',l,'gauge signings',len(gauges))

V,E = grid(2)
states = list(product([-1,1],repeat=4))
idx = [(V.index(i),V.index(j)) for i,j in E]
count = 0
for J in states:
    def score(z):
        return sum(j*z[u]*z[v] for j,(u,v) in zip(J,idx))
    for x in states:
        for y in states:
            for t in range(4):
                if x[t]==y[t]:
                    continue
                a = y[:t]+x[t:]
                b = x[:t]+y[t:]
                assert x==b[:t]+a[t:] and y==a[:t]+b[t:]
                cut = sum((u<t)!=(v<t) for u,v in idx)
                assert abs(score(x)+score(y)-score(a)-score(b))<=4*cut
                count+=1
print('directed splice tests',count)

from math import isqrt
def order(V):
    if len(V)<16:
        return sorted(V)
    k=isqrt(len(V))//2
    r,c=[min(range(k),key=lambda a:sum(z[i]%k==a for z in V)) for i in (0,1)]
    rest=[]
    cells={}
    for x,y in V:
        if x%k==r or y%k==c:
            rest.append((x,y))
        else:
            cells.setdefault(((x-r)//k,(y-c)//k),[]).append((x,y))
    assert all(len(S)<=len(V)/4 for S in cells.values())
    return [v for s in cells.values() for v in order(s)]+rest
for l in (8,16,32):
    V,E=grid(l)
    pos={v:i for i,v in enumerate(order(V))}
    assert len(pos)==len(V)
    width=max(sum((pos[x]<t)!=(pos[y]<t) for x,y in E) for t in range(len(V)))
    print("square side",l,"maximum prefix cut",width)
