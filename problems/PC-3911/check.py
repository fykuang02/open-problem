from math import sin,cos,pi,sqrt
from cmath import exp
def ratio(kappa,phi):
    def f(p):
        x=2*p-2*phi
        return -((1+kappa)*sin(x)*cos(2*phi)+cos(x)*sin(2*phi))/(1+kappa*sin(x)**2)
    def coef(n):
        return sum(f(2*pi*j/512)*exp(-2j*pi*j*n/512) for j in range(512))/512
    q=(sqrt(1+kappa)-1)/(sqrt(1+kappa)+1)
    assert abs(coef(6)/coef(2)-q*exp(-4j*phi))<1e-11
for k in (-.5,0,1,3):
    for phi in (0,.11,-.39,.7):ratio(k,phi)
def disk(n,z):
    s=0j
    for i in (-1,1):
        r=sqrt(z*(1+i/sqrt(3))/2)
        for j in range(512):
            v=1-r*exp(2j*pi*j/512)
            s+=(v/abs(v))**n/abs(v)
    return s.real/(2*512)
out=[]
for z in (.1,.4,.6,.8):
    a=disk(7,z)/disk(3,z)
    b=disk(-5,z)/disk(-1,z)
    assert abs(a-(1-5*z+5*z*z))<1e-10
    assert abs(b-(1-3*z+2*z*z))<1e-10
    out.append(a>0)
    print('a^2/r^2',z,'disk factors',round(a,4),round(b,4))
assert out==[True,False,False,True]
print('16 angular comparisons and both sign reversals passed')
