"""Independent integration of the Debye kernels, weak drive."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from math import atan, log, pi

def nodes(n,a=0,b=1):
    x,w=leggauss(n)
    return (a+b)/2+x*((b-a)/2),w*((b-a)/2)
u,wu=nodes(160)
beta=2/pi*(wu@(np.arctan(u)/u))-log(2)/2
X,WX=nodes(140,0,40)
WX/=2*np.cosh(X/2)**2
f=X**3/np.tanh(X/2)
assert abs(WX@f-pi**4/8)<1.e-10
# r=1-u^2 has density 1/(2 sqrt(1-r)).
r=1-u**2
W=np.outer(WX,wu)
def resp(t,w):
    d=t*t*f
    k=t*(1+d)/w
    z=np.outer(k,r)
    p=(1+3*d)/(1+d)
    slope=1-0.5*np.sum(W*p[:,None]*(z*z/(1+z*z)))
    loss=2/pi*np.sum(W*np.arctan(z))
    shift=log(t)-0.25*np.sum(W*np.log1p(z*z))
    return slope,loss,shift

def peak(w):
    lo,hi=0.,20*(1+w**(1/3))
    for _ in range(55):
        m=(lo+hi)/2
        if resp(m,w)[0]>0:
            lo=m
        else:
            hi=m
    return hi

print("endpoint constant %.9f, decade loss floor %.9f"%(beta,1/3-beta/(3*log(10))))
print("w, peak t, peak t/w^(1/3), normalized peak loss")
for w in (1e-6,1e-4,.05,1,20,1e4,1e6):
    t=peak(w)
    print("%g %.8f %.8f %.7f"%(w,t,t/w**(1/3),resp(t,w)[1]))
assert abs(peak(1e-6)-peak(1e-4))<.001
assert abs(peak(1e6)/100-peak(1e4)/1e4**(1/3))<.002
print("synthetic (t,w) : local slope/C and loss/plateau")
for t,w in ((1e-3,1.e-3),(1e-2,1e-6),(100,1e-6),(1,1e5)):
    print(t,w,*[round(x,6) for x in resp(t,w)[:2]])
# Compare with the original singular-weight integrals BEFORE integration by parts.
for k in (.01,.5,2,10,100):
    z=r*k
    h=z*z/(1+z*z)
    assert abs(np.sum(wu*(2*u*u/r*h))-.5*np.sum(wu*np.log1p(z*z)))<2e-11
    assert abs(np.sum(wu*(2*u*u/r*z/(1+z*z)))-np.sum(wu*np.arctan(z)))<2e-11
print("unintegrated kernel checks passed")
a,b=9.e7,1.e5
T0=(b/a)**.5
print("T0, omega0/(2 pi)",T0,b*T0/(2*pi))
TL,TH=.004,.012
L=log(TH/TL)
print("Hz, bound on qbar, numerical qbar, slope/C floor, numerical slope/C, ratio ceiling")
for freq in (1030,3740,14000):
    w=2*pi*freq/(b*T0)
    A=a*pi**4/8*(TH**3-TL**3)
    B=b*(TH-TL)
    h=2*pi*freq*L
    s0=1-(A+B)/(6*h)
    q0=4*(A/3+B)/(3*pi*h)
    y,z=nodes(24)
    s,q=z@np.array([resp(TL/T0*np.exp(L*i),w)[:2] for i in y])
    s2=(resp(TH/T0,w)[2]-resp(TL/T0,w)[2])/L
    assert abs(s-s2)<1e-11
    assert q<q0 and s>s0 and q>=(2*(1-s)-beta/L)/3
    print(freq,*[round(v,8) for v in (q0,q,s0,s,.5/s0)])
# Fig. 4 of Fefferman et al., modified distribution.
A=6.e7*pi**4/8*(TH**3-TL**3)
D=(A+B)/(4*2*pi*1030*L)
mu=.09
alpha=1/(1+2*mu)
s0=alpha-D/(1.5+mu)
print("modified law: lower slope/C and ratio upper bound",s0,(1.5-alpha)/s0)
assert (1.5-alpha)/s0<.813
def gap(mu):
    return 2/(1+2*mu)-1.5-D/(1.5+mu)
assert gap(.148)>0>gap(.149)
print("necessary threshold from the bound between .148 and .149")
