from itertools import permutations
from cmath import exp, pi
for N in range(3,9):
    M=(N-2)//2
    a,b=M+1,N-M-1
    z=[exp(2j*pi*k/q) for q in (a,b) for k in range(q)]
    assert max([abs(sum(t**j for t in z)) for j in range(1,M+1)]+[0])<1e-10
    c=[1]
    for t in z:
        c=[v-t*u for u,v in zip(c+[0],[0]+c)]
    expected=[0]*(N+1)
    for j,w in [(0,1),(a,-1),(b,-1),(N,1)]:expected[j]+=w
    assert max(abs(u-v) for u,v in zip(c,expected))<1e-10
    orders=set(permutations(range(1,N)))
    seen=set()
    todo=[tuple(range(1,N))]
    while todo:
        t=todo.pop()
        if t in seen:continue
        seen.add(t)
        for j in range(N-2):
            todo.append(t[:j]+(t[j+1],t[j])+t[j+2:])
    assert seen==orders
    print("N",N,"last collision cutoff",M,"orders joined",len(seen))
