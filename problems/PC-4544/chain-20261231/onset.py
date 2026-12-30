"""Certify uniqueness of the peak up to symmetry, and its area coefficient."""
from pathlib import Path
import runpy
from fractions import Fraction as F
q=runpy.run_path(str(Path(__file__).with_name('certify_intensity.py')))
q['check_polynomials']()

class I:
    def __init__(self,a,b=None):
        self.l=F(a)
        self.h=F(b) if b is not None else self.l
        assert self.l<=self.h
    def __add__(self,x):
        x=interval(x)
        return I(self.l+x.l,self.h+x.h)
    __radd__=__add__
    def __neg__(self):
        return I(-self.h,-self.l)
    def __sub__(self,x):
        return self+-interval(x)
    def __mul__(self,x):
        x=interval(x)
        a=[self.l*x.l,self.l*x.h,self.h*x.l,self.h*x.h]
        return I(min(a),max(a))
    __rmul__=__mul__
    def __truediv__(self,x):
        x=interval(x)
        assert x.l>0
        return self*I(1/x.h,1/x.l)
    def __pow__(self,k):
        result=I(1)
        for _ in range(k):result=result*self
        return result

def interval(x):
    return x if isinstance(x,I) else I(x)

def values(p,d):
    ret=[[I(0) for k in range(3)] for row in range(3)]
    for i,j,m in q['SHIFTS']:
        x,y=p+i,d+j
        def jet(poly):
            return (sum(c*x**a*y**b for a,b,c in poly),
                    sum(a*c*x**(a-1)*y**b for a,b,c in poly if a),
                    sum(b*c*x**a*y**(b-1) for a,b,c in poly if b))
        (g,u,v),*nums=[jet(poly) for poly in q['POLYS']]
        for row,(n,a,b) in zip(ret,nums):
            row[0]+=F(m,8)*n/g
            row[1]+=F(m,8)*(a*g-n*u)/(g*g)
            row[2]+=F(m,8)*(b*g-n*v)/(g*g)
    return ret

center=F(14715447538,10**11)
r=F(1,10**7)
one,two,three=values(I(0,r),I(center-r,center+r))
assert one[1].h<-F(1,1000)
assert -F(13,100)<one[2].l<=one[2].h<0
assert two[1].h<F(1,10000)
assert two[2].l>F(3,100)

l=F(14715447537913,10**14)
h=F(14715447537914,10**14)
def diff(d):
    a,b,_=values(I(0),I(d))
    return a[0]-b[0]
assert diff(l).l>0 and diff(h).h<0
one,two,three=values(I(0),I(l,h))
a,b,c=-one[1],-one[2],two[2]
lower=F(508064929521,10**12)
assert lower<one[0].l<=one[0].h<F(508064929522,10**12)
factor=(1+b/c)**2/(4*a*b)
print('axis root strictly between',l,h)
for name,v in zip(('height','a','b','c','prefactor'),(one[0],a,b,c,factor)):
    print(name,'outward at 10^-10',v.l*10**10//1,-((-v.h*10**10)//1))

todo=[(p,d,1) for p in range(1,20,2) for d in range(1,20,2)]
count=covered=depth=0
while todo:
    p,d,s=todo.pop()
    if p+d-2>=20*s:continue
    if p+1<=r*s and d-1>=(center-r)*s and d+1<=(center+r)*s:
        covered+=1
        continue
    count+=1
    depth=max(depth,s.bit_length()-1)
    if F(q['box'](p,d,s)[1],8*q['Q'])<lower:continue
    assert s<2**50
    todo.extend((2*p+i,2*d+j,2*s) for i in (-1,1) for j in (-1,1))
print('tested',count,'boxes inside derivative rectangle',covered,'largest depth',depth)
