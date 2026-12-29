from collections import Counter
L=5
def bit(x,y):return 1<<((x%L)*L+y%L)
tiles=[sum(bit(x+i,y+j) for i,j in ((0,0),(1,0),(-1,0),(0,1),(0,-1))) for x in range(L) for y in range(L)]
def Q(v):
    w=Counter()
    for a,b in v.items():
        for t in tiles:
            if not a&t:w[a|t]+=b
    return w
w=[Counter({0:1})]
for _ in range(5):w.append(Q(w[-1]))
def hop(v):
    return Counter({a^3:b for a,b in v.items() if a&3 in (1,2)})
from math import comb
for p in range(6):
    out=Counter()
    for j in range(p+1):
        u=hop(w[j])
        for _ in range(p-j):u=Q(u)
        for a,b in u.items():out[a]+=(-1)**(p-j)*comb(p,j)*b
    print('level, packing words, l1 commutator',p,len(w[p]),sum(map(abs,out.values())))
    if p>4:assert not any(out.values())
    if p==1:assert any(out.values())
