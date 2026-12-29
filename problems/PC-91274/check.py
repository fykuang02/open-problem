from fractions import Fraction as Q
assert Q(3,4)-Q(1,2)-1==-Q(3,4)
assert 2*(-Q(3,4))*2==-3
# 1 - (1-z)^(1/3) = a*z+b*z^2+O(z^3)
a,b=Q(1,3),Q(1,9)
assert 3*a==1 and 3*a*a-3*b==0
assert 3*b==Q(1,3)
for C in (Q(1,7),Q(3,4),Q(2)):
    d=3/C
    assert 1-C*d/3==0
    assert d-C*d*d/6==Q(3,2)/C
# rational cube ratios with t/u close to 1
for n in [10,100,1000]:
    w=Q(n-1,n)
    t=w**3
    d=1-t
    delta=(3*(1-w)-d)/(d*d)
    assert abs(delta-b*3)<2*Q(1,n)
    print(n,delta)
print('dilation, Taylor jet and maximum verified')
