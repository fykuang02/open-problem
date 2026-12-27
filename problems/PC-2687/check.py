"""Deterministic radial quadrature. The numbers are dimensionless model tests."""
from math import exp, sin, cos, sqrt, log, pi, expm1
from scipy.integrate import quad

a,A=0.7,1.8

def integrate(f,l,h):
    return quad(f,l,h,epsabs=1e-10,epsrel=1e-11,limit=400)[0]

def bulk(r):
    return 2.4*exp(-r/2.5)

def mixed(r,alpha,phi):
    b=bulk(r)
    s=A*exp(-alpha*r)/(r+a)
    c=1.4*sqrt(b*s)*cos(1.3*r+phi)
    return b+c,b*b+2*b*s+2*(b+s)*c+c*c

def width(R,alpha,phi):
    u=integrate(lambda r:r*A*exp(-alpha*r)/(r+a),0,R)
    v=integrate(lambda r:r*(A*exp(-alpha*r)/(r+a))**2,0,R)
    u+=integrate(lambda r:r*mixed(r,alpha,phi)[0],0,min(R,400))
    v+=integrate(lambda r:r*mixed(r,alpha,phi)[1],0,min(R,400))
    if R < 400:
        u+=integrate(lambda r:r*bulk(r),R,400)
        v+=integrate(lambda r:r*bulk(r)**2,R,400)
    return u*u/v

for r in [.1,1,7,15]:
    s=A*exp(-.04*r)/(r+a)
    J=lambda ph: s+mixed(r,.04,ph)[0]
    q=(J(0)-J(pi)+1j*(J(1.5*pi)-J(.5*pi)))/4
    assert abs(q-.7*sqrt(s*bulk(r))*(cos(1.3*r)+1j*sin(1.3*r)))<1e-12
print('four-phase reconstruction passed')
for zeta in [-1.,0.,.7]:
    f=-expm1(-zeta)/zeta if zeta else 1.
    corr=integrate(lambda s:expm1(-2*zeta*s)/s,0,1)
    for phi in [.1,.1+pi]:
        D=integrate(lambda r:r*mixed(r,0,phi)[1],0,400)/A**2
        errors=[]
        for R in (1e4,1e5,1e6):
            den=(R*f)**2/width(R,zeta/R,phi)
            errors.append(abs(den-(log(R/a)-1+corr+D)))
        assert errors[-1]<.003 and errors[-1]<errors[0]
        print('zeta',zeta,'phase',round(phi,3),'D',round(D,5),'final error',round(errors[-1],6))
assert abs(width(500,.05,0)/width(900,.05,0)-1)<1e-7
assert abs(width(4000,-.05,0)/(2*4000/.05)-1)<.01
print('positive plateau and growing rim passed')
