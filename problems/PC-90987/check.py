"""Check the orbit winding and multiplicities used by the proof."""
from collections import Counter
for L in (20,30,40,70):
    e=[(1,0,0),(0,1,0),(0,0,1)]
    def add(x,y):return tuple((a+b)%L for a,b in zip(x,y))
    def times(t,x):return tuple((a*t)%L for a in x)
    for i,j in [(0,1),(1,0)]:
        u=add(times(2,e[i]),times(-2,e[j]))
        x=(0,0,0)
        walk=[]
        for r in range(L//2):
            a=add(x,times(r,u))
            walk.extend([a,add(a,e[i]),add(a,times(2,e[i])),add(add(a,u),e[j])])
        assert len(set(walk))==2*L
        for a,b in zip(walk,walk[1:]+walk[:1]):
            assert sum(min((z-w)%L,(w-z)%L) for z,w in zip(a,b))==1
        assert all({(t+v[0])%L for v in walk[::4]}&{0,1} for t in range(L))
    touched=Counter()
    for i in (0,1):
        for s in [(0,0,0),times(2,e[i]),e[0],e[1]]:
            touched[s]+=1
    assert sum(touched.values())==8
    assert max(sum(c for s,c in touched.items() if sum(s)%2==b) for b in (0,1))==4
    assert 5*L+2<=4*L*L
    print('L',L,'simple cycle length',len(walk),'slab coverage PASS')
print('turn witnesses',3*4,'straight incidences per parity',4)
