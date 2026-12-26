from itertools import product
from math import ceil
from collections import deque

for L in (3,4,5,6,7):
    tests=0
    for seq in product(range(-2,3),repeat=L):
        if sum(seq)<=0: continue
        tests+=1
        good=[j for j in range(L) if all(sum((seq*2)[j:j+k])>0 for k in range(1,L+1))]
        assert len(good)>=ceil(sum(seq)/2)
    print("cycle length",L,"positive totals",tests)

def orbit(n,s):
    seen={s}
    q=deque([s])
    while q:
        v=q.popleft()
        for i in range(n):
            for h in (-1,1):
                a,b,c=[1<<((i+j)%n) for j in (-h,0,h)]
                if v&a and v&b and not v&c:
                    w=v^b^c
                    if w not in seen: seen.add(w);q.append(w)
    return seen

for n in (4,6,8):
    m=n//2+1
    num=0
    for v in range(1<<n):
        if v.bit_count()<m: continue
        r=orbit(n,v)
        for j in range(n):
            assert any(w&(1<<j) for w in r)
            if v!=(1<<n)-1: assert any(not (w&(1<<j)) for w in r)
        if v.bit_count()==m: assert 1+sum(1<<i for i in range(1,n,2)) in r
        num+=1
    print("row N",n,"mobile states",num)

# The capacity claim depends only on total holes. Check every possible total.
for N,d in ((4,2),(4,3),(6,3),(8,4),(12,5)):
    M=N**(d-1); C=N//2-1; r=(N//2)**(d-1)
    totals=0
    for h in range(r*(C+1),M*C+1):
        extra=h-r*(C+1)
        assert 0<=extra<=r*(C-1)+(M-2*r)*C
        totals+=1
    print("N,d",N,d,"attainable eligible totals",totals)
