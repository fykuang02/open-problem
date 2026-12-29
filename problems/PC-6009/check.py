from itertools import product
from fractions import Fraction as F
from math import log
steps=[tuple(z if j==k else 0 for j in range(3)) for k in range(3) for z in (-1,1)]
def test(m,fun,t):
    n=0
    for x in product(range(m),repeat=3):
        if not fun(x):continue
        n+=1
        assert sum(fun(tuple((a+b)%m for a,b in zip(x,v))) for v in steps)==t
    return F(n,m**3)
a=test(3,lambda x: sum(x)%3!=0,3)
b=test(7,lambda x: (x[0]+2*x[1]+3*x[2])%7!=0,5)
c=test(3,lambda x:max(x)<2,3)
print('densities',a,b,c)
for p,q,f in [(F(31,70),F(9,280),F(1,2))]:
    assert p+q+F(21,40)==1
    assert p*a+q*f*c==F(3,10)
    assert F(21,40)*b==F(9,20)
    print('third volume',q,'fraction',f)
    assert q/27*(-f*log(f)-(1-f)*log(1-f))>=log(2)/840-1e-16
x=6e-5
g=log(2)/840+x*log(x)+(1-x)*log(1-x)-x*log(2)
print('entropy floor %.10f, gap %.10f'%(log(2)/840,g))
assert g>0.00013
