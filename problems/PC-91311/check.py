from fractions import Fraction as F
from math import comb, factorial
n=5*10**9
t=F(7,5)
r=F(56,25)
eta=F(1,100)
d=F(5,4)
Y=F(4,3)
def exp_upper(x):
    a=b=F(1)
    for i in range(1,32):
        a=a*x/i
        b+=a
    return b+a*x/32/(1-x/33)
def exp_lower(x):
    return sum(x**j/factorial(j) for j in range(16))
assert exp_upper(F(7,8))<F(5,2)
assert 16/(1-4*F(1,10000))<17
assert t*exp_upper(F(308,1000))/(1-F(308,1000))<5

for u,R,C,B,L,J,M,E in [(F(7,10),36,23,5,2800,320,11,70000),(F(0),13,6,2,850,101,F(41,10),8000)]:
    g=F(5,2) if u else F(1)
    assert d*d*(2+t*t)+Y*d*(2+t*t)+u*d*g*(1+2*d)+5*u*g+2*Y*(g-1)<=R
    assert t*((1+F(11,2)*u)*2*d+u*d+Y*(1+u*d))<=C
    assert 2+u*(2*d+Y)<=B
    assert t*4*R+u*C+4*C+t*B<J
    flight=17*F(101,100)*(R+r*C+5*B)+12*u*R+8*C*(t+eta*u)+2*u*B+4*B*(1+2*(1+(r+eta)*t+F(1,1000)))
    rest=17*R*F(1001,1000)+4*B+4*u*R+F(41,10)*(B+t*C)+u*B
    assert max(flight,rest)<L
    assert exp_upper(F(71,100)*(t*t+2*u))<M
    assert F(142,100)*(L+5*J)*M<E
    print('radii',t,u,'local',float(flight),float(rest),'total numerator',E)

assert 41*(F(707107,10**6)/29+F(1,n))<1
assert F(1,4)-F(1,n)>F(707107,10**6)*F(3535,10000)
assert exp_lower(F(3535,10000)*4)>4
assert exp_lower(F(3535,10000)*8/3)>F(5,2)
assert F(3,4)**2*F(3,5)**2*min(F(9,1160),F(369,120640))>F(1,2000)
u=F(7,10)
corr=F(8000,n)*2000/t**4
vac=F(415352508954,10**12)-F(8000,n)-corr
assert vac>F(4144,10000)>F(1,1+F(14142,10000))
assert 1/(1-F(55,n))<1+F(2,10**8)
for k in (3,4):
    factor=factorial(k)/F(14142,10000)**k/(1-F(55,n))
    S=factor*sum(comb(2*j,j)/t**(2*j)/u**(k-j) for j in range(k+1))
    upper=F(411869250858,10**12)/(1-F(55,n))+S*70000/n+corr
    assert S<114 and upper<F(4144,10000)
    print('weight',k,'post-correction upper',float(upper))
assert F(366748284316,10**12)/(1-F(55,n))+corr<vac
assert F(707108,10**6)**11*(F(707108,10**6)+24*F(707107,10**6))<F(391,1000)
assert F(391,1000)+corr<vac
print('correction at most',float(corr),'vacuum at least',float(vac))
