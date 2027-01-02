"""Thermodynamic examples and a simulated critical-line test. Standard library."""
from math import exp, log, pi, sqrt
from decimal import Decimal as D, getcontext
A=.4*.51**-1.5
B=pi**2*.25*1.13/.51**.5
l=.18; r=.22
slope=(r*log(r)-l*log(l))/(r-l)
intercept=l*log(l)-slope*l
star=exp(slope-1);eps=(star+intercept)/4

def balanced(x):
    a,b=.46,.48
    for _ in range(65):
        y=(a+b)/2
        if 2.5*A*y**1.5+.5*B*x*x/sqrt(y)>1:b=y
        else:a=y
    curv=15*A/4*sqrt(y)-B*x*x/(4*y**1.5)
    c=x*(2*B*sqrt(y)-(B*x)**2/(y*curv))
    G=A*y**2.5+B*x*x*sqrt(y)-y
    g=.5*(x*log(x)-slope*x-intercept)+eps
    gx=.5*(log(x)+1-slope)
    y1=y+(-5*g+2*x*gx)/3
    assert abs(g)<eps+1e-14 and abs(gx)<.052 and .45<y1<.49
    assert 1.5/curv+.5*(x+5*intercept/3)-5*eps/3>.40
    return y,c,G,g,y1
print('x_star epsilon lower_scale upper_scale',star,eps,eps/(.4*.49**2.5),eps/(.4*.45**2.5))
for x in (l,.20,r):
    y,c,*_=balanced(x)
    print('x y c c/x',x,round(y,8),round(c,8),round(c/x,8))
def eta(x,j):
    v=balanced(x)
    return v[0 if j==0 else 4]/x
def pressure(e,j):
    a,b=l,r
    for _ in range(53):
        x=(a+b)/2
        if eta(x,j)>e:a=x
        else:b=x
    y,c,G,g,y1=balanced(x)
    return (e*x+G+j*g)/(.4*(e*x)**2.5)
low=max(eta(r,0),eta(r,1));high=min(eta(l,0),eta(l,1))
sample=[low+(high-low)*i/70 for i in range(71)]
dev=max(abs(pressure(e,1)-pressure(e,0))for e in sample)
print('common mu/T range, sampled max normalized pressure difference',low,high,dev)
assert dev<eps/(.4*.45**2.5)

# Simulated scale-invariant grand pressure. No measured data here.
getcontext().prec=52
a,b=map(lambda v:D(str(v)),(A,B))
xc=D('.17'); lam=D('.08'); k=D('.30'); amp=D('.04'); power=D('2.012')
def yroot(x,crit=None):
    lo,hi=D('.4'),D('.55')
    for _ in range(165):
        y=(lo+hi)/2;u=y.sqrt()
        d=D('2.5')*a*y*u+b*x*x/(2*u)
        if crit is not None:
            t=x/y-crit
            if t>0:d+=amp*(D('2.5')*y*u*t**power-power*x*u*t**(power-1))
        if d>1:hi=y
        else:lo=y
    return (lo+hi)/2
y=yroot(xc);crit=xc/y
curv=D('3.75')*a*y.sqrt()-b*xc*xc/(4*y*y.sqrt())
yx=-b*xc/y.sqrt()/curv;yz=-k/(2*y.sqrt()*curv)
target=2*(lam-xc*yz)/(xc*(y-xc*yx))
def observables(x):
    y=yroot(x,crit);t=x/y-crit;u=y.sqrt()
    assert t>0
    p=a*y*y*u+b*x*x*u+amp*y*y*u*t**power
    Y=2*u*(k+amp*power*lam*t**(power-1))
    return D('1.5')*p,Y
print('critical ratio target',float(target))
for i in [3,4,5,6,7]:
    h=D(10)**(-i)
    cols=zip(*(observables(xc+j*h) for j in (1,2,3,4)))
    de,dY=[sum(w*x for w,x in zip((-1,3,-3,1),col)) for col in cols]
    err=abs(dY/de-target)
    print('step ratio absolute_error error_over_step',
          float(h),float(dY/de),float(err),float(err/h))
assert err<D('0.0001')
