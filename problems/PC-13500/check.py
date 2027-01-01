"""Image kernel normalized to c=L=1. Cross-check in real space."""
from math import asinh, exp, log, pi, sinh, sqrt, cos, sin, asin

def W(x):
    return 1/(sqrt(1+x*x)+x)

def i(x):
    return asinh(x)+x*W(x)

def root(f,lo,hi):
    for _ in range(80):
        mid=(lo+hi)/2
        if f(mid)>0:hi=mid
        else:lo=mid
    return (lo+hi)/2

def integral(f,lo,hi,n=8000):
    h=(hi-lo)/n
    return h/3*(f(lo)+f(hi)+sum((4 if k%2 else 2)*f(lo+h*k) for k in range(1,n)))

for tau in [0.1,1,3,6,9]:
    s=root(lambda s:s-(1-exp(-2*s))/2-tau,0,tau+1)
    x=sinh(s)
    upper=4*pi*exp(-s)
    lower=32*exp(-tau-1.5)
    assert abs(2*pi*(i(x)-tau)/x-upper)<1e-10
    a=exp(tau+1.5)/8
    # Integrate overlap deficit and independently its integration by parts.
    def direct(u):
        r=2*a*sin(u)
        return 2*pi*W(r)/sqrt(1+r*r)*(4/pi)*(u+sin(u)*cos(u))*2*a*cos(u)
    direct_value=integral(direct,0,pi/2,80000)+4*pi*W(2*a)-4*tau/a
    ibp=16*integral(lambda u:W(2*a*sin(u))*cos(u)**2,0,pi/2,80000)-4*tau/a
    assert abs(direct_value-ibp)<2e-6*ibp and lower<=ibp<=upper
    def f(y):
        return i(y)-tau-4/pi*exp(-tau-1.5)*y
    lo=root(f,0,x)
    hi=root(lambda y:-f(y),x,100*exp(tau))
    assert lo<x<hi and abs(f(lo))+abs(f(hi))<1e-11
    print("tau, lower, disk, upper, ratio, width/(L exp(tau)) interval",
        *(round(q,9) for q in [tau,lower,ibp,upper,upper/lower,2*lo/pi*exp(-tau),2*hi/pi*exp(-tau)]))
print("limiting ratio",pi*exp(1)/8)
