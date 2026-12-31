from fractions import Fraction as Q
from itertools import combinations

# Check monotone boundary likelihood ratios on a finite 3x3 square at q=4.
edges = [(i,j) for i,j in combinations(range(9),2) if
         abs(i//3-j//3)+abs(i%3-j%3)==1]
edges.sort(key=lambda e:4 not in e)
def marginal(wiring):
    out = [0]*16
    for mask in range(1<<len(edges)):
        cc = list(range(9))
        def join(u,v):
            a,b=cc[u],cc[v]
            if a!=b:
                cc[:] = [a if z==b else z for z in cc]
        for u,v in wiring:
            join(u,v)
        for j,(u,v) in enumerate(edges):
            if mask>>j & 1:
                join(u,v)
        out[mask&15] += (2**mask.bit_count()) * 4**len(set(cc))
    return [Q(x,sum(out)) for x in out]
free = marginal([])
part = marginal([(0,1),(0,2)])
wired = marginal([(0,j) for j in range(1,9) if j!=4])
for lo,hi in [(free,part),(part,wired),(free,wired)]:
    ratios = [x/y for x,y in zip(hi,lo)]
    assert all(ratios[i] <= ratios[i | (1<<j)] for i in range(16) for j in range(4))
print('wired/free likelihood extremes',ratios[0],ratios[-1])
for iota in (Q(1,2),Q(4,5)):
    p = 2/(2-iota)
    pp = p/(p-1)
    assert pp==2/iota
    print('scaling dimension',iota,'pressure power',p,'tail power',pp)
