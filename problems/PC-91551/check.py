from fractions import Fraction as F
for k in (10,100,1000,10000):
    v=sum((k*(k+1)-j*(j-1))**2 for j in range(1,k+1))
    assert abs(F(9*v,k**5)-F(24,5))<F(25,k)
    print(k,'scaled linear variance %.8f'%(9*v/k**5))
for h in [F(1,10),F(1,5),F(235,1000)]:
    e=(F(1,2)-17*h/8)/8
    b=F(1,2)+h/8+2*e
    a=F(1,2)-h/8-e
    assert 1<a+b and b+2*h<1 and 2*(b-a)>h/2 and 3*a+5*h/2<2
    print(h,'separations',a,b)
