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

def shifted_ratio(kappa, phi, h):
    # Project directly onto the complex displacement harmonics.
    def coef(n):
        ans=0j
        for j in range(1024):
            psi=2*pi*j/1024
            x=2*(psi-phi)
            source=-((1+kappa)*sin(x)*cos(2*phi)+cos(x)*sin(2*phi))
            ans+=exp(1j*(1-n)*psi)*source/(h+kappa*sin(x)**2)
        return ans/1024
    observed=coef(7)/coef(3)
    qh=(sqrt(1+kappa/h)-1)/(sqrt(1+kappa/h)+1)
    assert abs(observed-qh*exp(-4j*phi))<1e-11
    return abs(observed)
for kappa in (-0.4,3.0):
    for sign in (-1,1):
        values=[shifted_ratio(kappa,.31,1+sign/k**2) for k in (2,3,6)]
        assert max(values)-min(values)>1.e-3
        print('contrast,sign,moduli at k=2,3,6 for ks=1',kappa,sign,*(round(x,8) for x in values))
