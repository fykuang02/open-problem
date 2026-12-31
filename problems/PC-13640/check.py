from fractions import Fraction as F
from itertools import product
from math import prod

# Two rooted single-edge graphs on (0,1),(2,3), roots 0 and 3.
# E[x_1^p x_2^q ...] on S^3 from explicit coordinate multiplicities.
def moment(indices):
    if len(indices)%2:
        return F(0)
    num = 1
    for i in range(4):
        c = indices.count(i)
        if c%2:
            return F(0)
        num *= prod(range(1,c,2))
    return F(num,prod(range(4,4+len(indices),2)))

def avg(edges,v):
    val = F(0)
    for colors in product(range(4),repeat=len(edges)):
        js = [[k for k,e in zip(colors,edges) if i in e] for i in range(4)]
        if any(js[0]):
            continue
        val += moment(js[1])*moment(js[2])*prod(v[i] for i in js[3])
    return val
for x,y in [(F(0),F(1)),(F(-3,5),F(4,5)),(F(1),F(0))]:
    v=(x,y,0,0)
    path=[(0,1),(1,2),(2,3)]
    assert avg(path,v)==x/16
    assert avg(path+[(0,3)],v)==x*x/16
    assert avg([(1,2)]*2,v)==F(1,4)
    print('terminal overlap',x,'path',avg(path,v),'with extra terminal factor',avg(path+[(0,3)],v))
