from fractions import Fraction as F
from itertools import product
from math import factorial
def upper(x,k):
    terms=[(x/2)**(2*i+k)/(factorial(i)*factorial(i+k)) for i in range(14)]
    return sum(terms)+2*(x/2)**(28+k)/(factorial(14)*factorial(14+k))
for D,a in ((5,6008),(7,5036)):
    x=F(a,10000)
    kappa=D*upper(x,1)**2*upper(x,0)**(2*D-2)
    assert kappa<1
    print("D, upper endpoint, margin in millionths (down)",D,x,(1-kappa)*10**6//1)
# Edges oriented from smaller to larger vertices. Charge +1 at 0 and -1 at 3.
edges=[(0,1),(0,2),(1,2),(1,3),(2,3)]
def replay(k):
    q=[1,0,0,-1]
    active=set(range(4))
    seen=set()
    while any(q):
        u=min(i for i in active if q[i])
        total=0
        for j,(x,y) in enumerate(edges):
            if u not in (x,y):continue
            v=x+y-u
            if v not in active:continue
            flow=k[j] if u==x else -k[j]
            total+=flow
            q[v]+=flow
            seen.add(j)
        if total!=q[u]:return False
        q[u]=0
        active.remove(u)
    return all(j in seen or a==0 for j,a in enumerate(k))
def walk(k):
    arc=[]
    for edge,a in zip(edges,k):arc.extend([edge if a>0 else edge[::-1]]*abs(a))
    stack=[0];out=[]
    while stack:
        v=stack[-1]
        for i,(x,y) in enumerate(arc):
            if x==v:
                arc.pop(i);stack.append(y);break
        else:out.append(stack.pop())
    assert not arc
    w=tuple(out[::-1])
    assert w[-1]==3 and all(x!=z for x,z in zip(w,w[2:]))
    steps=list(zip(w,w[1:]))
    assert k==tuple(steps.count(e)-steps.count(e[::-1]) for e in edges)
    return w
hist=[k for k in product(range(-3,4),repeat=5) if replay(k)]
assert len(set(map(walk,hist)))==len(hist)
assert any(max(map(abs,k))>1 for k in hist)
print("distinct reconstructed walks",len(hist))
