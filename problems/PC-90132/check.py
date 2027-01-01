from fractions import Fraction as Q
from math import prod
from collections import Counter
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
    if right:
        go(1,-a)
        go(0,a+1)
        go(1,0)
        go(0,L+1)
    else:
        go(0,0)
        go(2,-L-1)
    assert len(seq)==len(set(seq))
    r=[sum(y*y for y in q) for q in seq[1:-1]]
    assert max(r)<(L+0.5)**2 and (min(r)<a*a)==bool(bits)
    assert any((a-1)**2<=v<a*a for v in r)==bool(bits)

    return seq

for a in (24,36):
    w=a//4
    F={(j,i) for j in range(w-(w%2==0)) for i in range(1,w,2)}
    for u in (False,True):
        for s in (set(),F,*[{x for x in F if rng.random()<.4} for _ in range(15)]):
            assert len(path(a,u,s))==len(path(a,False,set()))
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

# At a=28, M=21 bits. Compare the law choosing exactly one downward
# detour uniformly with the law choosing all with probability 1/M
# and none otherwise. All counts below use common denominator M.
def time_counts(seq):
    c=Counter(enumerate(seq))
    c.update((t,x,y) for t,(x,y) in enumerate(zip(seq,seq[1:])))
    return c

a=28
w=a//4
F={(j,i) for j in range(w) for i in range(1,w,2)}
M=len(F)
assert M==21
for right in (False,True):
    single=Counter()
    for bit in sorted(F):
        single.update(time_counts(path(a,right,{bit})))
    mixed=time_counts(path(a,right,F))
    none=time_counts(path(a,right,set()))
    for k,c in none.items():
        mixed[k]+=(M-1)*c
    assert mixed==single
    print("right" if right else "antipodal", "all first-order time slots agree, hits 1 vs 1/21")
assert len(path(a,False,F))==len(path(a,True,F))
