from math import sqrt,atan,pi
from fractions import Fraction as F

def primitive(s):
    # radial integral int_0^1 min(1,s^2/r^4) dr after angular bounding
    return sqrt(s)+s*s*(s**(-1.5)-1)/3
for j in [2,4,8,12]:
    s=10.**(-j)
    assert primitive(s) <= 4*sqrt(s)/3+1.e-15
    def angular(r,k=12.):
        return 2/k*atan(k/r)
    assert all(0<angular(r)<=pi/12 for r in (s,sqrt(s),.01))
    print("s",s,"squared envelope / sqrt(s)",format(primitive(s)/sqrt(s),".9f"))
# Change of basis in a rank-two singular pencil
a=[1,1,0]; b=[2,5,0]
def transform(v):
    x,y,z=v
    return x+y,2*x-y,z
def form(weights,v,w):
    return sum(d*x*y for d,x,y in zip(weights,transform(v),transform(w)))
u=(1,2,4); v=(1,-1,9)
assert form(a,u,v)==form(b,u,v)==0
for g,t in [(u,2),(v,5)]:
    assert F(form(b,g,g),form(a,g,g))==t
    for e in [(1,0,0),(0,1,0),(0,0,1)]:
        assert form(b,g,e)==t*form(a,g,e)
print("singular pencil slopes and orthogonality passed")
