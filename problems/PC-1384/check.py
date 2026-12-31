from fractions import Fraction as F
from math import prod
from decimal import Decimal as D, getcontext
getcontext().prec=60
a=D(2)/3
src=[D(k) for k in [2,3,4]]
rule=[D(3)-a.sqrt(),D(3)+a.sqrt()]
for k in range(4):
    assert abs(sum(x**k for x in src)/3-sum(x**k for x in rule)/2)<D('1e-54')
err=F(2,4**11)+F(1,2**21)
assert err<F(1,10**6)
def det(a):
    if not a:
        return F(1)
    return sum((-1)**j*z*det([r[:j]+r[j+1:] for r in a[1:]]) for j,z in enumerate(a[0]))
x=[2,3,5,8,13]
c=[[F(1,i+j) for j in x] for i in x]
for i,t in enumerate(x):
    minor=[row[:i]+row[i+1:] for j,row in enumerate(c) if i!=j]
    assert det(minor)/det(c)==2*t*prod(F(t+y,t-y)**2 for y in x if t!=y)
assert 2**(8*2)>320*2**5 and 2**(23*2)>2*2**4
print("two-mode panel matched degrees 0 through 3")
print("uniform bound",err)
print("Cauchy cofactor checks",len(x))
