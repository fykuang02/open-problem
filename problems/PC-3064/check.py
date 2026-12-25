"""Compare full prefix-invariant fibers, chord tests and actual small components."""
from itertools import product
from collections import Counter,defaultdict
def test(L,b,q,N,X):
    k=b+2
    words=[s for s in product(range(q+1),repeat=L)
           if sum(s)==N and sum(j*a for j,a in enumerate(s))==X]
    def g(s):
        z=[0]
        for i,a in enumerate(s):
            for _ in range(a):z.append(z[-1]+i-b*(len(z)-1))
        return z
    c=(X-b*N*(N-1)//2)//N
    def m(z,d):return min(v-i*d for i,v in enumerate(z))
    def allm(s):
        z=g(s)
        return tuple(m(z,d) for d in range(-b*N,L+1))
    def full(z,d):return min(0,z[-1]-N*d)
    keys={s:allm(s) for s in words}
    cnt=Counter(keys.values())
    empty=0
    for s in words:
        z=g(s)
        chord=all(m(z,d)==full(z,d) for d in (c,c+1))
        assert chord==all(m(z,d)==full(z,d) for d in range(-b*N,L+1))
        empty+=chord
    parent={s:s for s in words}
    def find(s):
        while parent[s]!=s:s=parent[s]
        return s
    for i in range(L-k+1):
        db={}
        for s in words:
            key=s[:i]+s[i+k:]
            t=db.setdefault(key,s)
            assert keys[t]==keys[s]
            parent[find(s)]=find(t)
    com=Counter(find(s) for s in words)
    assert max(com.values())<=max(cnt.values())
    print((L,k,q,N,X),'D',len(words),'chord',empty,'largest fiber',max(cnt.values()),'largest component',max(com.values()))
for z in [(12,4,1,39),(12,4,2,37),(14,3,1,26),(14,3,1,32),(9,1,2,44),(10,2,2,31)]:
    L,b,q,X=z
    test(L,b,q,round(2*X/(L-1)),X)
