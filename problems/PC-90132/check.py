from fractions import Fraction as Q
from math import prod
from random import Random
rng=Random(123)

def path(a,right,bits):
    L=4*a
    w=a//4
    rows=w-(w%2==0)
    seq=[(0,0,L+1)]
    def go(i,end):
        while seq[-1][i]!=end:
            q=list(seq[-1])
            q[i]+=1 if q[i]<end else -1
            seq.append(tuple(q))
    go(2,a);go(0,1)
    for j in range(rows):
        go(1,j)
        for i in (range(1,w) if j%2==0 else range(w-1,0,-1)):
            used=i%2 and (j,i) in bits
            if i%2:go(2,0 if used else 2*a)
            go(0,i+1 if j%2==0 else i)
            if i%2:go(2,a)
    go(0,a);go(1,0);go(2,0 if right else -a)
    go(0,L+1 if right else 0)
    if not right:go(2,-L-1)
    assert len(seq)==len(set(seq))
    r=[sum(y*y for y in q) for q in seq[1:-1]]
    assert max(r)<(L+0.5)**2 and (min(r)<a*a)==bool(bits)
    assert any((a-1)**2<=v<a*a for v in r)==bool(bits)

    return len(seq)

for a in (24,36):
    w=a//4
    F={(j,i) for j in range(w-(w%2==0)) for i in range(1,w,2)}
    for u in (False,True):
        for s in (set(),F,*[{x for x in F if rng.random()<.4} for _ in range(15)]):
            assert path(a,u,s)==path(a,u,set())
for d in (1,3,12):
    B=64
    nodes=[0,1]+[B*j*j for j in range(1,d+1)]
    weights={x:Q(1,prod(x-y for y in nodes if y!=x)) for x in nodes}
    v={x:t/weights[0] for x,t in weights.items()}
    assert all(sum(t*x**j for x,t in v.items())==0 for j in range(d+1))
    T=sum(t for t in v.values() if t>0)
    assert (T-1)/T<=Q(8,B)
    print("order",d,"smaller hit probability",float((T-1)/T))
print("68 geometric checks passed")
