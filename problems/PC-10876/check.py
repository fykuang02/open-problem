from fractions import Fraction as F
from itertools import product
def flip(a,s):
    y,x,w,v=a
    return -s*x,-s*y,w,v
steps=[p for p in product((-1,0,1),repeat=4) if sum(map(abs,p))==1]
for a in steps:
    for s in (1,-1):
        p=flip(a,s)
        assert p in steps and flip(p,s)==a
        assert p[0]+s*p[1]==-a[0]-s*a[1]
        assert p[0]-s*p[1]==a[0]-s*a[1]
    assert flip(flip(a,1),-1)==flip(flip(a,-1),1)
print("checked eight steps and both diagonal signs")
prev=F(8)
for scale,block in [(F(17,2),F(3,4)),(F(9),F(1))]:
    cost=max(scale-block,8*block)
    length=scale+6*block
    hits=26+length-4*prev
    assert 8*block<scale and cost<=8 and hits<=8
    print("cost, length, hit powers",cost,length,hits)
    prev=scale
assert 26+18-4*prev==26-18==8
print("cutoff",F(8,26))
