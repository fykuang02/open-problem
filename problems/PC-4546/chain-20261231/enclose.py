"""Directed interval check for the stronger entropy coefficient. Python 3 + mpmath."""
import math
from mpmath import iv

iv.dps = 26
Q = iv.mpf
one = Q(1)
log = iv.ln
root = iv.sqrt
def atanh(x):
    return log((1+x)/(1-x))/2

def cost(p,q):
    return log(4)-1+p-log(1+p)-log(1-q*q)/2-p*q*atanh(q)

def choose(c):
    # This floating-point search ONLY selects trial points.
    if c <= .5:
        return 0.,0.
    g = c*math.atanh(c)
    if g >= c/(1+c):
        return 1.,min(1.,(g/(1-g)-c)/(1-c))
    l,h = 0.,1.
    for _ in range(40):
        m=(l+h)*.5
        v=c*m
        if (1-v*v)*math.atanh(v)/v > (1-c)/c:
            l=m
        else:
            h=m
    return (l+h)*.5,0.

def interval(c):
    # Lower bounds by tangents in -log(1-z^2)/2 on [0,c] and z on [c,1].
    t,u = choose(float(c.mid))
    t,u = Q(max(0.,min(1.,t))),Q(max(0.,min(1.,u)))
    z=c*t
    y=-log(1-z*z)/2
    cap=-log(1-c*c)/2
    f=cost(c,z)
    slope=1-2*c if t==0 else 1-c-c*(1-z*z)*atanh(z)/z
    l1=min((f-y*slope).a,(f+(cap-y)*slope).a)
    z=c+(1-c)*u
    g=cost(z,c)
    slope=z/(1+z)-c*atanh(c)
    l2=min((g+(c-z)*slope).a,(g+(1-z)*slope).a)
    return min(l1,l2),min(f.b,g.b)

a=Q(57)/100
r=root(1+a*a)
I=(log(4)-2)*a+2*(r-1)-a*log(a+r)+a*log(1+a*a)/2+iv.atan2(a,one)
K=-log(2*root(2))+root(2)*log(1+root(2))+iv.pi/4
n=12000
dx=(1-a)/n
lo=hi=Q(0)
for i in range(n):
    x=a+(2*i+1)*dx/2
    l,h=interval(x/root(1+x*x))
    lo=lo+l
    hi=hi+h
err=n*dx*dx/4
lb=(I+K+dx*lo-err)/2
ub=(I+K+dx*hi+err)/2
print('lower',lb,'upper',ub)
assert lb>Q(71752)/100000 and ub<Q(71753)/100000
