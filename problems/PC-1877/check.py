"""Check odd-dimensional exact transforms and the boundary bridge marginals."""
from math import sqrt, exp, pi, isclose, fsum

def exact(d,p):
    if not p:
        return d/(2*(d-1))
    z=d*sqrt(p)
    R=1.
    for k in range(1,(d+1)//2):
        R=1/(R+(2*k-1)/z)
    return .5*d/(d-1+z*R)

for d in (3,5,15,101,1001,10001):
    errs=[]
    for p in [0.]+[10**(i/8) for i in range(-64,65)]:
        q=sqrt(p+.25)
        a=q+.5
        m=.5/a
        one=.5*(.5+1/(8*q*q))/a**2
        v=exact(d,p)
        assert v>=m-1e-13
        errs.append(abs(v-m-one/d))
        assert errs[-1]<=1/(2*d*(d-1))+1.5/d**2
        if d==3:
            z=3*sqrt(p)
            assert isclose(v,1.5/(2+z*z/(z+1)))
    print('dimension, max scaled Laplace error',d,round(d*d*max(errs),7))

def g(t,x):
    return exp(-x*x/(4*t))/sqrt(4*pi*t)
for t,l in ((1,.2),(1,2),(7,1),(7,3)):
    v=.4*t
    h=.001
    def density(x):
        return (g(t-v,x-l)-g(t-v,x+l))*x*g(v,x)/v
    mass=h*fsum(density(i*h) for i in range(30000))
    assert isclose(mass,l*g(t,l)/t,rel_tol=1.e-10)
    second=h*fsum(density(i*h)*(i*h)**2 for i in range(30000))/mass
    assert isclose(second,6*v*(1-v/t)+(v*l/t)**2,rel_tol=1.e-10)
    print('bridge mass and radial second moment',t,l,round(mass,8),round(second,8))
