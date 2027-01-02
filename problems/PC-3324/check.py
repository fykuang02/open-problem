"""Check finite-dose thresholds and invert the additive spin-flip model."""
from math import pi,tan,tanh,cosh,sqrt,log,exp,expm1
def F(a):
    return 2*a/(tanh(a)+a/cosh(a)**2) if a else 1
def inverse(f,y,l,r):
    assert f(l)<y<f(r)
    for _ in range(65):
        m=(l+r)/2
        if f(m)<y:l=m
        else:r=m
    return (l+r)/2
def ag(v):
    # Digamma difference by shifting both arguments beyond 64
    x=.5
    out=0.
    for _ in range(64):
        out+=v/(x*(x+v))
        x+=1
    def asym(z):
        return log(z)-.5/z-1/(12*z**2)+1/(120*z**4)-1/(252*z**6)+1/(240*z**8)
    return out+asym(x+v)-asym(x)
d=1.236
phi=2.067833848e-15
print('orbital span',2*pi*8*d*10e-18/phi)
for mode,m in [('log',lambda t:log(t/2.504)),('linear',lambda t:t/2.504-1)]:
    D=m(2.504)-m(2.466)
    DB=m(2.839)-m(2.761)
    M=m(2.839)
    def R(xi,U):
        x=d/xi*sqrt(D)
        return tan(x)/x*F(d/xi*sqrt(U+M))
    a=inverse(F,DB/D/(R(10,4)/F(d/10*sqrt(4+M))),0,3)
    need_U=(a*10/d)**2-M
    needed_xi=1/inverse(lambda u:R(1/u,4),DB/D,.01,1)
    print(mode,'dose ratio, a, U lower, xi upper (nm)',DB/D,a,need_U,needed_xi)
    print('xi (nm), maximal ratio, dose loss (K), min extra, min surface multiplier')
    for xi in (5,10,15):
        r=R(xi,4)
        loss=-2.839*expm1(-D*r) if mode=='log' else 2.504*D*r
        print(xi,r,loss,DB-D*r,DB/D/r)
    assert R(5,4)<1.18 and need_U>75
    if mode=='log':
        ratio=2.761*inverse(ag,DB,0,.5)/(2.466*inverse(ag,D,0,.5))
        print('spin-flip rate ratio',ratio)
        assert 2.04<ratio<2.06
K=.302/3.814/25
print('K minimum, orbital xi threshold (nm), extra K at 10 nm',
      K,sqrt(12*K)*phi/(2*pi*2.11e-18),K-(2*pi*2.11e-9*1e-8/phi)**2/12)
# Direct integration of the extremizing trace with midpoint quadrature.
for a in (.25,1.,2.):
    value=sum((cosh(a*(k+.5)/20000)/cosh(a))**2 for k in range(20000))/20000
    assert abs(value*F(a)-1)<1e-8
