"""Check the cancellation identities on a nested six-charge hierarchy."""
from collections import defaultdict
from itertools import product
from math import factorial

def partitions(n):
    if n == 0:
        yield ()
        return
    b=1<<(n-1)
    for p in partitions(n-1):
        yield p+(b,)
        for j,u in enumerate(p):
            yield p[:j]+(u|b,)+p[j+1:]

# nested doublets inside a quartet and one disjoint doublet
children={3:(1,2),12:(4,8),48:(16,32),15:(3,12),63:(15,48)}
nodes=list(children)
def below(a):
    yield a
    for b in children.get(a,()):
        yield from below(b)

def proper(a,b):return a!=b and (a&b)==a

links=[]
for s,(l,r) in children.items():
    for c in below(l):
        for d in below(r):
            tags=tuple(a for a in nodes[:-1] if proper(a,s)
                       and (proper(c,a) or proper(d,a)))
            links.append((s,c,d,tags))

parts=list(partitions(6))
charges=list(product((-1,1),repeat=6))
def qarray(sig):
    return [sum(s for i,s in enumerate(sig) if (1<<i)&a) for a in range(64)]
qq={sig:qarray(sig) for sig in charges}
def info(q,p):
    neutral=tuple(a for a in nodes[:-1] if all(q[a&b]==0 for b in p))
    values=tuple(sum(q[c&b]*q[d&b] for b in p) for s,c,d,_ in links)
    return neutral,values

groups=defaultdict(int)
checks=0
for sig,q in qq.items():
    for p in parts:
        N,V=info(q,p)
        for a in N:
            # Neutrality survives charge reversal. Only marked terms change sign.
            flip=tuple(-s if (1<<i)&a else s for i,s in enumerate(sig))
            M,W=info(qq[flip],p)
            assert M==N and W==tuple(-z if a in link[3] else z for z,link in zip(V,links))
            key=(sig,N,a,tuple(z for z,link in zip(V,links) if a not in link[3]))
            groups[key]+=(-1)**(len(p)-1)*factorial(len(p)-1)
            checks+=1
        # At the root remove all crossing links, testing the full grouped sum.
        key=(sig,N,63,tuple(z for z,link in zip(V,links) if link[0]!=63))
        groups[key]+=(-1)**(len(p)-1)*factorial(len(p)-1)
assert checks>0 and all(v==0 for v in groups.values())
print('partitions',len(parts),'sign assignments',len(charges),'link types',len(links))
print('neutral sign reversals',checks,'cancellation groups',len(groups))
print('PASS')
