"""Exact enclosures of logistic masses, square-lattice DOS and transport."""
from fractions import Fraction as F
from math import isqrt, factorial
U=10**12
pi0,pi1=F(31415926,10**7),F(31415927,10**7)
def atan(q,n):return sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(n))
assert pi0<16*atan(5,10)-4*atan(239,5)<16*atan(5,11)-4*atan(239,4)<pi1
def floor(x):return x.numerator//x.denominator
def lo(x):return F(floor(x*U),U)
def hi(x):return -lo(-x)
def sq(x):return F(isqrt(floor(x*U**2)),U)
def dos(x):
    assert 0<x<=4
    a,b,c,d=F(1),x/4,F(1),x/4
    for _ in range(6):
        a,b=hi((a+b)/2),sq(a*b)+F(1,U)
        c,d=lo((c+d)/2),sq(c*d)
    return lo(1/(4*pi1*a)),hi(1/(4*pi0*d))
def integral(x):
    m=512; step=x/m**2
    low=sum((2*i-1)*dos(i*i*step)[0] for i in range(1,m+1))*step
    high=sum((2*i+1)*dos(i*i*step)[1] for i in range(1,m))*step+(sq(step)+F(1,U))/pi0
    return low,high
def exp_bounds(x):
    y=sum(F(x)**i/factorial(i) for i in range(52))
    return y,y+2*F(x)**52/factorial(52)
def tail(j):
    a,b=exp_bounds(j)
    return 2/(1+b),2/(1+a)
assert exp_bounds(F(694,1000))[0]>2
T=F(1,125)
L,H=F(125,1000),F(147,1000)
delta=F(83,1000)
assert (1-F(26,800))*delta>10*T and H+delta<F(26,100)
density_error=dos(L-delta)[1]*T*F(694,1000)/(1-F(26,800))+tail(10)[1]/2
print('density hole bounds',float(integral(L)[1]+density_error),float(integral(H)[0]-density_error))
assert integral(L)[1]+density_error<F(4,100)<integral(H)[0]-density_error
x0=4/pi1**2-F(26,100)*integral(F(26,100))[1]/2
x1=4/pi0**2
Dmin=1-F(26,800);Dmax=2-Dmin
Xlo=x0*Dmin*(1-tail(10)[1])
Xhi=x1*Dmax+tail(10)[1]*F(3,2)*x1
Ylo=-9*x1*tail(10)[1]
Yhi=-Ylo
for j in range(10):
    p,q=tail(j);r,s=tail(j+1)
    l=L-(j+1)*delta/10
    h=H+(j+1)*delta/10
    low=4*l*((2-h*h/8)*dos(h)[0]-x1/4)*Dmin**2
    high=4*h*(2*dos(l)[1]-x0/4)*Dmax**2
    assert low>0 and q>=p>=s
    Ylo+=(p-s)*low
    Yhi+=(q-r)*high
print('bare X and Y bounds',float(Xlo),float(Xhi),float(Ylo),float(Yhi))
spread=(Xhi/Xlo)**2*Yhi/Ylo
print('bare ratio spread',float(spread))
assert Xlo>0 and Ylo>0
for i in [1,2,3,4,5]:
    rem=9*x1*tail(10)[1]
    rat=F(100+i,100-i)**2
    val=(Xhi/Xlo)**2*rat*(Yhi*rat)/(Ylo+rem-rem*rat)
    print(i,float(val))

assert Ylo+rem-rem*rat>0 and val<F(341,100)
assert 341**20<4**19*100**20
