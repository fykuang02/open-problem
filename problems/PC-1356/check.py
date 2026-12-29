"""Rational enclosures for conditional update errors and passage separation."""
from fractions import Fraction as F

def expbounds(x):
    if x<0:
        a,b=expbounds(-x)
        return 1/b,1/a
    t=S=F(1)
    for n in range(1,241):
        t*=x/n
        S+=t
    return S,S+t*x/(241-x)
def lo(x): return expbounds(F(x))[0]
def hi(x): return expbounds(F(x))[1]
e=F(1,10**6)
M=2**76
assert hi(36)/M < e and M/lo(68)<e
assert hi(-24)<e and hi(-40)<e
assert 2*hi(F(38,10))/M<e
# field sign at beta 1.7 and 1.9
assert 2*hi(51)<M and lo(57)>2*M
ph=1/(1+hi(F(6,25)))
pw=1/(1+lo(F(6,5)))
pwl=1/(1+hi(F(6,5)))
assert pwl*lo(-2)-11*e > F(3,100)
assert pwl*(1-hi(-2))/2-5*e>F(1,12)
gap=F(18,1000)
assert ph*(1-hi(F(-4,5)))/2-5*e>F(1,12)+gap
assert pw*(1-lo(F(-4,5)))/2+5*e<F(1,12)-gap
failure=2*hi(-256**2*gap**2/2)
assert failure<F(1,20000)
# m>=1 shell covariance upper bounds, successive ratio under 1/10000
varloss=40*20*e+4*104*(8*e+9*4*e)/(1-F(1,10000))
assert varloss<F(2,100)
print("N=256 order failure upper %.9f"%failure)
print("summed off-site absolute covariance upper %.9f"%varloss)
print("both slopes > 0.03 throughout [0,1]")
