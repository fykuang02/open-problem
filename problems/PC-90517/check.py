"""Marked transport and winding multiplicities, without diagonalization."""
from itertools import product, combinations
from collections import Counter

def slides(n):
    ends=Counter()
    moves=Counter()
    for w in product('fud',repeat=n):
        d=w.count('f')+2*w.count('d')
        if not 0<d<n:continue
        charged=False
        for i in range(n):
            if w[i]=='u' and w[(i+1)%n]=='d':charged=True
            if w[i]!='f' or w[(i+1)%n]=='u':continue
            charged=True
            a=list(w)
            for k in range(1,n):
                b,c=(i+k-1)%n,(i+k)%n
                if a[c]!='f':
                    moves[tuple(a),b]+=1
                    assert moves[tuple(a),b]<=d
                a[b],a[c]=a[c],a[b]
                assert a[i]==w[(i+1)%n] and a[c]=='f'
                ends[tuple(a)]+=1
                assert ends[tuple(a)]<=d*d
        assert 'd' not in w or charged
    return sum(ends.values())
def winding(n,d):
    edge=Counter()
    total=0
    for start in combinations(range(n),d):
        for a in start:
            S=set(start)
            if (a+1)%n in S:continue
            total+=1
            used=set()
            def hop(b):
                b%=n
                c=(b+1)%n
                assert b in S and c not in S and b not in used
                used.add(b)
                edge[tuple(sorted(S)),b]+=1
                S.remove(b)
                S.add(c)
            hop(a)
            orig=sorted((x-a)%n for x in start)+[n]
            for j in range(d-1,0,-1):
                for x in range(orig[j],orig[j+1]):hop(a+x)
            for x in range(1,orig[1]):hop(a+x)
            assert S==set(start) and len(used)==n
    assert max(edge.values())<=3*d*n*n
    return total
for n in range(3,11):
    print(n,'marked endpoints',slides(n),'loops',sum(winding(n,d) for d in range(1,n)))
