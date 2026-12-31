"""An exact example of the obstacle and the signed energy expansion."""
from fractions import Fraction as F
from itertools import product
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def sub(x,y):return [a-b for a,b in zip(x,y)]
for d in [2,3,4]:
    box=list(product(range(3),repeat=d))
    nbr=[[j for j,y in enumerate(box) if sum(abs(a-b) for a,b in zip(x,y))==1] for x in box]
    def A(v):return [a-sum(v[j] for j in nbr[i])*F(1,2*d) for i,a in enumerate(v)]
    v=[F(1+sum(x),27) if x[0]==1 else F(0) for x in box]
    rho=[F(1,2)]*len(v)
    h=[F(1,2) if x else F(1,4) for x in v]
    f=[z+t for z,t in zip(h,A(v))]
    assert min(f)>=0 and max(sub(h,rho))<=0 and dot(v,sub(rho,h))==0
    # An arbitrary test potential w gives an unconstrained test output s.
    w=[F(sum(x)-2,9) for x in box]
    s=sub(f,A(w))
    dv=sub(w,v)
    assert dot(dv,A(dv))==dot(w,sub(h,rho))+dot(w,sub(rho,s))+dot(v,sub(s,rho))
    assert dot(dv,A(dv))>0
print("Obstacle complementarity and signed identity passed in dimensions 2, 3 and 4.")
