from itertools import product
# 0 and 1 encode a large turn requesting the left or right block.
# 2 represents either orientation of a small turn (no external request).
for k in range(1,12):
    worst=0
    for edges in product(range(3), repeat=k-1):
        g=sum(v<2 for v in edges)
        candidates={i for i in range(1,k-1) if edges[i-1:i+1]==(1,0)}
        sel=max(({i for i in range(1,k-1) if i%2==j} for j in (0,1)),
                key=lambda subset:len(subset & candidates))
        assert 2*len(sel)>=k-3
        owners={}
        dropped=0
        for i,v in enumerate(edges):
            if v==2 or not sel.intersection((i,i+1)): continue
            owner,=sel.intersection((i,i+1))
            if owners.setdefault(i+v,owner)!=owner:
                assert i+v in candidates-sel
                dropped+=1
        assert 4*dropped<=g
        worst=max(worst,dropped)
    print(k,3**(k-1),worst)
