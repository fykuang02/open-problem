"""Sufficient thresholds in the fixed-time theorem. Standard library."""
from decimal import Decimal as D,getcontext
getcontext().prec=68
def first_right(x):
    return int(x)+1

T=D(2000); eta=D('0.05'); gamma=eta; g=D(30); e=D(1).exp()
rate=gamma*T
limit=rate/2+D(1)/4
C=D(5)/2
C0=(2*e*(1+e**(-2)/(2*e-2))).sqrt()
assert C0<C
print('C estimate %.10f   usable C'%C0,C)
cone=2*e*T+1
print('direct cone %.10f    first N for direct < 1:'%cone,first_right(cone))
assert (cone-10883).exp()*10883>1 and (cone-10884).exp()*10884<1
print('direct <=1/N for N >= 10884')
A=C**2*g**2*T**2*(1+T)/2
print('cavity amplitude constant',A,'term <1 for N >=',first_right(A))
def report(amp):
    print('M <= R/N with R =',amp)
    print('  population coefficient (bounded source)',limit*amp**2)
    print('  population < 1 (bounded source) from',first_right(limit.sqrt()*amp))
    print('  renewal denominator positive from',first_right(rate.sqrt()*amp))
    print('  population < 1 (renewal) from',first_right((rate+1).sqrt()*amp))
    print('  population < 1/N (renewal sufficient) from',first_right(amp**2+rate))
report(A+1)
D0=D(5)+2+gamma/2
h=D('1.5').ln()/(D0+g)
L=g*g*h*h/32
c=eta*(-eta*T).exp()*(h/2)*L**2
avg=c*((eta*1000).exp()-1)/(eta*1000)
print('h %.15g lower amplitude %.15g/N'%(h,L))
print('lower coefficient %.12g   time-averaged coefficient %.12g'%(c,avg))
assert 8*(2*e*h-7).exp()>L and 9*(2*e*h-8).exp()<L
assert 3*h**2/2<L
print('direct lower test passes from N = 9 (old tail), N = 3 (first crossings)')
mu=D('0.3')
alpha=mu.exp()-(-mu).exp()
d=D(4100)
rho=(alpha*T-mu*d).exp()/(1-(-2*mu).exp()).sqrt()
assert rho<D('1e-5')
assert (alpha*T-mu*4087).exp()*4088>1 and (alpha*T-mu*4088).exp()*4089<1
b=g*g*((d/gamma).sqrt()+rho*T.sqrt())*(d.sqrt()+rho)*(T**3/3).sqrt()
print('refined alpha %.12g tail %.12g cavity constant %.12g'%(alpha,rho,b))
assert b+1<D(852300000000)
print('refined direct <= 1/N from N = 4089')
report(D(852300000000))
