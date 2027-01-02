from math import sqrt, exp, cos, isclose
from fractions import Fraction as F

def dot(a,b): return sum(x*y for x,y in zip(a,b))
def scatter(v,w,n):
    a = dot([x-y for x,y in zip(v,w)],n)
    return ([x-a*z for x,z in zip(v,n)], [x+a*z for x,z in zip(w,n)], a)
def dens(v): return exp(-dot(v,v)/2 + .4*cos(v[0]))
v,w=(1.,0.,0.),(-1.,0.,0.)
n=(1/sqrt(2), -1/sqrt(2),0.)
u,t,a=scatter(v,w,n)
v1,w1,b=scatter(u,t,[-x for x in n])
assert isclose(a,b) and a>0 and sum(abs(x-y) for x,y in zip(v1+w1,list(v+w)))<1e-13
x,y=dens(v)*dens(w),dens(u)*dens(t)
gain=.25*(sqrt(x)-sqrt(y))**2
assert gain>0 and isclose(gain,.25*(x+y-2*sqrt(x*y)))
for s in (F(1,9),F(3,7),F(1)):
    scale=lambda z:[float(s)*q for q in z]
    assert isclose(scatter(scale(v),scale(w),n)[2],float(s)*a)
    J=F(5,7)
    e=s*s*J
    assert J-(1/(s*s)-1)*e==e
    print("speed",s,"weak gain fraction",e/J)
print("strict integrand example",gain)
