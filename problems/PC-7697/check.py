from fractions import Fraction as F
from itertools import product
dirs=[(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]
def wheel(x,y):
    rim=[(x+a,y+b) for a,b in dirs]
    return {frozenset((rim[i],j)) for i in range(6) for j in ((x,y),rim[i-1])}
A=wheel(0,0)
for i,j in product(range(-3,4),repeat=2):
    r=i*i+j*j+i*j
    assert len(A & wheel(i,j))=={0:12,1:5,3:1}.get(r,0)
for a,v in [(88,F(3,100)),(89,F(1,4)),(93,F(4,5))]:
    t=F(a,100)
    z=(1-t*t)/(1+t*t)
    d=sum(z**(k.bit_count()+(k^((k*2)%64+k//32)).bit_count()) for k in range(1,64))
    b=(1-d)/(1+d)
    gap=b**4*(1-68*d)
    assert 68*d<1 and gap>v
    print(t,"lower bound rounded down to millionths",gap*10**6//1)
