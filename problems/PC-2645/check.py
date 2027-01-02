"""Exact exponent checks close to and away from the threshold."""
from fractions import Fraction as F
for g in (F(4,3)+F(1,10**6), F(27,20), F(7,5), F(19,10)):
    P = 1+g
    b = (max(F(5,6),2/P)+F(6,7))/2
    a = (F(2,7)+min(F(1,3),2-2*b))/2
    d = ((1-3*a)/2+(1-b)/2)/2
    s = ((1-a)/2+min(F(1,2),a+d))/2
    margins = (b*P-2,2-a-2*b,a+2*s-1,a+d-s,1-b-2*d,1-2*s,3*a-b,a-d,b-s)
    assert min(margins)>0
    K = int(1/(a+2*s-1))+1
    assert 1+K*(1-a-2*s)<0
    print("gamma",g,"a,b",a,b,"smallest strict power",min(margins),"K",K)
assert 3*F(2,7)==F(6,7) and F(2,7)+2*F(6,7)==2
