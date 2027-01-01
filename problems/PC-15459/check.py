"""Exact checks of connector bookkeeping, inversion and exponent balances."""
from itertools import product
from fractions import Fraction as Q

for h,M in [(1,3),(2,4),(4,3)]:
    L=h+2
    images=set()
    lengths=set()
    for data in product(range(2*h*M),repeat=3):
        counts=[64*M,128*M,64*M,64*M,64*M]
        straight=[20*L]*5
        for i,z in enumerate(data,1):
            m,r=divmod(z,2*h)
            counts[i]+=m
            counts[4]-=m
            straight[i]+=r
            straight[4]-=r
        assert min(straight)>=14*L and min(counts)>0
        lengths.add(2*L*sum(counts)+sum(straight))
        d=[2*h*a+b for a,b in zip(counts,straight)]
        v=(d[0]+d[4],d[1]-d[3],d[2])
        assert v not in images
        images.add(v)
    assert len(images)==(2*h*M)**3 and len(lengths)==1
    print(h,M,len(images),next(iter(lengths)))
# Intervening shifts for distinct sides in cyclic order.
a=[(1,0),(0,1),(-1,0),(0,-1)]
for start in range(4):
    for length in (1,2,3):
        assert any(sum((a*2)[i][j] for i in range(start,start+length)) for j in range(2))
assert 2*13-3*7==5 and 13+11-3*6==6
for b in (Q(7,19), Q(6,13)):
    scale=1/(2-b)
    assert scale*(b-1)==scale-1
    print("length power, slope power",scale,scale-1)
