from math import log
from fractions import Fraction as F
assert F(1,8)>F(2,19)
for r in [4,8,12,16]:
 eta=2.**(-r)
 ratios=[]
 for k in [0,1,7,24,60]:
  def term(j):
   x=2.**(j-k)
   return x**8*log(2+x**8)/((1+x)*(1+eta*x)**20)
  ratios.append(sum(term(j) for j in range(k+r+18))*eta**7/(1+log(1/eta)))
 print('dyadic smoothing index, largest scaled finite sum',r,format(max(ratios),'.7g'))
