from fractions import Fraction as F
def q(x):
    return F(str(x))
assert 1/(F(49,99)*q(1.495))-1 < q(.352)
assert F(50,9900)/(1/q(1.352)-F(1,2))<q(.022)
assert F(50,99)/(1/q(1.022)-F(1,2))<q(1.1)
l=q(.011)
assert 1/(F(1,2)-2*l)<3
assert (2+6*l)/(1-6*l)<q(1.5)**2
assert q(1.5)/q(.63)<q(2.5)
# 8/3 < e < 2.72 by the exponential series.
assert (q(1.5)*q(2.72))**2<q(5.2)**2*q(.63)
assert ((q(.478)*44-2)/q(5.25))**3>44
assert (2*(1-2*l-F(2,11)))**2>q(2.5)
assert (1+l)/(1-l)<q(1.03)
den=1-(1+l)**2/2
m1=q(1.1)*(q(5.2)*44+q(1.03))/(300*den)
assert q(1.225)**2>q(1.5)
m2=l*(q(5.2)*q(1.225)*11+q(1.03))/den
assert max(m1,m2)<q(1.9)
print("race first moment bounds rounded up to thousandths", *(-((-1000*x)//1) for x in (m1,m2)))
