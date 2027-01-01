"""Count legal flips through the cycle space, and compare a path determinant."""
from collections import Counter
def run(H):
    sites = [(t,u) for t in range(H+1) for u in range(-H,H+1) if not (t-u)%2]
    edges = [(s,d) for s in sites for d in (s,(s[0]+1,s[1]-1),(s[0]+1,s[1]+1)) if d in sites]
    pivots,cycles = {},[]
    for i,(s,d) in enumerate(edges):
        mask = (1<<sites.index(s)) | (1<<(len(sites)+sites.index(d)))
        flip = 1<<i
        while mask:
            bit = mask.bit_length()-1
            if bit not in pivots:
                pivots[bit] = mask,flip
                break
            m,f = pivots[bit]
            mask ^= m
            flip ^= f
        else:
            cycles.append(flip)
    ns = Counter()
    for k in range(1<<len(cycles)):
        flip = 0
        for j,f in enumerate(cycles):
            if (k>>j)&1:
                flip ^= f
        lost = sum((1 if s!=d else -1) for i,(s,d) in enumerate(edges) if (flip>>i)&1)
        assert lost>=0 and lost%2==0
        ns[lost//2]+=1
    def paths(t,x,y):
        col = Counter({x:1}) if abs(x)<=H else Counter()
        for _ in range(t):
            col = Counter({u:col[u-1]+col[u+1] for u in range(-H,H+1)})
        return col[y]
    count = 0
    for t,u in sites:
        for s,v in sites:
            if s<t+2:
                continue
            def p(i,j):
                return paths(s-t-2,u+i,v+j)
            count += p(-1,-1)*p(1,1)-p(-1,1)*p(1,-1)
    assert ns[0]==1 and ns[1]==count
    print("H",H,"cycle rank",len(cycles),"N1",count,"flips",sorted(ns.items()))
for H in range(2,6):
    run(H)
