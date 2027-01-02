"""Stress-test zone inversion and evaluate a two-channel stack. No fitted intensities."""
from math import pi, cos, sin, exp, log, sqrt
d=3.38/11.7
def c(l):return cos(2*pi*d*l)
T=(1-c(3))/(1-c(1))
assert 0<T<1
def invert(y1,y3):
    f=lambda a:(1-T)*exp(-9*a)+T*y1*exp(-8*a)
    assert 0<y3<=f(0)+1e-12
    lo,hi=0.,1.
    while f(hi)>y3: hi*=2
    for i in range(90):
        m=(lo+hi)/2
        if f(m)>y3:lo=m
        else:hi=m
    a=(lo+hi)/2
    r=y1*exp(a)
    return a,(1-r)/(r-c(1))
for alpha in [0.,.25,.75,1.8]:
    for b in [-.95,-.5,0.,.7,1.]:
        y=lambda ell:exp(-alpha*ell**2)*(1+b*c(ell))/(1+b)
        a,h=invert(y(1),y(3))
        assert max(abs(a-alpha),abs(h-b))<1.e-11
print('zone test T, lower bound on J1/J0 when alpha=0',T,(1+c(1))/2)
def profiles(l,mode=1):
    s=sin(pi*.20/2)
    r=(sqrt(1+s*s)-s)**2
    f=lambda x:(1-r)**2/(1+r**2-2*r*cos(2*pi*x))
    p,q=f(l),f(l-.5)
    ab=(2*l*3.82/11.7)**2
    z=ab/(1+ab)
    env=exp(-1.8*l*l)*(1+.55*c(l))/1.55
    return (1-z)*env*(p+.08*q),(1+z)*env*(.10*p+.86*mode*q)
for l in [0,.25,.5,1,1.5]:
    a,b=profiles(l)
    print('L, c, ab, total',l,*[round(v,6) for v in (a,b,a+b)])
S=lambda l:sum(profiles(l))
for mid in [0,.5]:
    ls=[mid+j*1e-4 for j in range(-2100,2101)]
    im=max(range(len(ls)),key=lambda i:S(ls[i]))
    peak=S(ls[im])
    left=max(i for i in range(im) if S(ls[i])<peak/2)
    right=min(i for i in range(im+1,len(ls)) if S(ls[i])<peak/2)
    width=(right-left)*1e-4
    print('total maximum and outer half-height width on grid',ls[im],width)
    assert abs(ls[im]-mid)<.05 and .15<width<.25
a,b,t=[sum(profiles(.5,m)) for m in [0,2,1]]
print('b-only alternating channel, detwinned totals a,b and a/b',a,b,a/b)
assert abs((a+b)/2-t)<1.e-12 and profiles(0)[0]>profiles(0)[1] and profiles(.5)[0]<profiles(.5)[1]
