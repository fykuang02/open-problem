"""Exact checks of a failed single-site criterion and certified block costs."""
from fractions import Fraction as F
from itertools import product
from math import comb
m=lambda k:F(9**k-1,9**k+1) if k>=0 else -m(-k)
sites=list(product([-1,1],repeat=2))
coef=[sum(m(1+x+y)*(x**r)*(y**s) for x,y in sites)/4
      for r,s in product([0,1],repeat=2)]
failure=sum(abs(a)*F(2)**(i.bit_count()-1) for i,a in enumerate(coef))
print("m Fourier",*[str(c) for c in coef])
print("weighted at log 2",failure)
assert failure>1
# Local dimension 2. The interaction weight max/min is 9, hence
# any two forward kernels with common right messages have ratio >= 1/81.
theta=F(80,81)
r=1
while 16*theta**r*1000*(3*r)>1:
    r+=1
L=3*r
w=F(1,1000*L)
print("first certified r, block length",r,L)
assert 16*theta**r<=w
# e^{j w} <= (1-j w)^{-1}. Bound weighted costs for the three
# interior cases, then the two edge cases.
ratios=[(F(1,2)+2*w)/(1-3*w),(F(1,2)+w)/(1-4*w),
        F(1,2)/(1-5*w),(1+2*w)/(1-3*w),1/(1-4*w)]
for i,v in enumerate(ratios):
    assert v<=(F(3,4) if i<3 else 1+F(1,100*L))
print("cost upper bounds",*[str(x) for x in ratios])
net=F(r,4*L)-F(1,100)
assert net>F(1,16)
print("net loss in units of p",net)
