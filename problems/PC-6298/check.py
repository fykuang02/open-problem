"""PC-6298. Standard-library synthetic checks. Dimensionless units."""
from math import sqrt, prod, isclose
from random import Random


def invert(t,f,k2):
    def slope(i,j):
        return (f[j]-f[i])/(t[j]**2-t[i]**2)
    def part(i,j,k):
        a,b,c=t[i],t[j],t[k]
        return (slope(i,j)-slope(j,k))*(a+b)*(a+c)*(b+c)/(c*c-a*a)
    left,right=part(0,1,2),part(1,2,3)
    R=left/right
    a,b,c,d=t
    assert 1<R<1+(d-a)*(b+c)/(a*(b+c+d))
    Q=(d-a)*(b+c)/(R-1)
    h=2*(Q-a*(b+c+d))/(sqrt((a-b-c-d)**2+4*Q)+a+b+c+d)
    p=left*prod(x+h for x in t[:3])/(a+b+c+h)
    B=slope(0,1)-p/((a+b)*(a+h)*(b+h))
    A=f[0]-B*a*a+p/(a+h)
    return h,(A+B*k2)*h/p-1,p/(B*h)


def trial(params,display=False):
    wall,esc,flip,v,h,bulk,D=params
    nu=wall+esc+2*flip
    fit=[]
    for s,gain in [(0.,.38),(.7,3.4),(1.9,1.2)]:
        k2=(s+bulk)/D
        t=[sqrt(k*k+k2) for k in (.0,.9,2.1,4.2,7)]
        f=[(s+wall+v*v/(s+nu)*(x*x-k2)+esc*x/(x+h))/gain for x in t]
        hh,X,Y=invert(t[:4],f[:4],k2)
        assert isclose(hh,h,rel_tol=1e-7)
        pred=(X+(t[-1]**2-k2)/Y+t[-1]/(t[-1]+hh))
        assert isclose(pred,f[-1]*gain/esc,rel_tol=1e-7)
        fit.append((s,X,Y))
        if display:print(f's {s} h {hh:.6f} X {X:.6f} Y {Y:.6f}')
    s,x,y=fit[0]
    u,X,Y=fit[1]
    a=(u-s)/(X-x)
    vv=sqrt(a*(u-s)/(Y-y))
    n=y*vv*vv/a-s
    r=a*x-s
    for m,b,c in fit:
        assert isclose((m+r)/a,b,rel_tol=1e-7)
        assert isclose(a*(m+n)/vv**2,c,rel_tol=1e-7)
    result=(r,a,(n-r-a)/2,vv)
    for val,truth in zip(result,params):
        assert isclose(val,truth,abs_tol=1e-7)
    if display:print('wall, escape, flip, speed',*(round(i,6) for i in result))


def length(wall,esc,flip,v,h,bulk,D):
    k=sqrt(bulk/D)
    d=v*v/(wall+esc+2*flip)
    if d*k*k<=wall:
        return 'sheet edge'
    lo,hi=0,k
    for _ in range(64):
        y=(lo+hi)/2
        z=sqrt(k*k-y*y)
        if wall-d*y*y+esc*z/(z+h)>0:
            lo=y
        else:
            hi=y
    return f'longitudinal {1/hi:.6f} transverse {1/sqrt(k*k-hi*hi):.6f}'


par=(.08,.4,.26,1.6,.9,.9,1.1)
trial(par,True)
for speed in [1.6,.25]:
    print(speed,length(*par[:3],speed,*par[4:]))
rng=Random(6298)
for _ in range(300):
    params=[rng.uniform(.12,1.35) for i in range(7)]
    trial(params)
print('300 synthetic inversions passed, including unused wavenumber and Laplace rate')
