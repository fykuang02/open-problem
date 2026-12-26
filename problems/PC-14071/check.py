"""Kinematics and scaled integrals for the constant-density collision model."""
import numpy as np
from math import pi, tan
from scipy.integrate import quad
from scipy.special import roots_legendre
rng=np.random.default_rng(14071)
def soft(x,d):
    a=.5*d+np.arcsin(np.tan(d/2)*np.cos(x+d/2))
    return a,d-a
def q(x):return np.where(x<=pi/2,x,x-pi)
x,y=np.sort(rng.uniform(.001,pi-.001,(2,40000)),axis=0)
a,b=soft(x,y-x)
assert min(a.min(),b.min())>0
assert np.max(abs(np.sin(x)+np.sin(a)-np.sin(y)-np.sin(b)))<2.e-13
F=q(x)-q(y)+q(a)+q(b)
assert np.max(abs(F/pi-np.rint(F/pi)))<1.e-13
jump=abs(F)>1.
assert np.min((np.sin(x)+np.sin(a))[jump])>=1.
X=np.maximum(x,a)
Y=np.minimum(y,pi-b)
A,B=soft(X,Y-X)
assert np.max(abs(A-np.minimum(x,a)))<1.e-12
assert np.max(abs(B-np.minimum(pi-y,b)))<1.e-12
assert np.max(Y-X)<=pi/2
print('40000 labeled collisions, sorted chart, momentum and threshold checks passed')
for z in [.04,.11,.2]:
    dx=1.e-5
    deriv=(4*soft(dx,z-dx)[1]-soft(2*dx,z-2*dx)[1])/(2*dx)
    assert abs(deriv-tan(z/2)**2)<1.e-9
    print('endpoint',z,'contraction %.8f'%deriv)
def integral(fun,lo,hi):
    return quad(fun,lo,hi,epsrel=1.e-11,limit=100)[0]
# Central canonical chart, d<=0.10. Split the interpolation kinks exactly.
z,w=roots_legendre(96)
def dissipation(T):
    cap=min(.10/T,100.)
    v=cap*(1+z[:,None])/2
    d=v*T
    width=np.sqrt(T)
    u=d/width
    total=0.
    for l,r in ((-1-u,np.minimum(-1.,1-u)),(np.minimum(-1.,1-u),np.maximum(-1.,1-u)),(np.maximum(-1.,1-u),1.)):
        m=(r+l)/2+(r-l)*z/2
        x=pi/2+width*m
        a,b=soft(x,d)
        assert x.min()>pi/3 and (x+d).max()<2*pi/3
        force=.5*pi*(np.clip(m+u,-1,1)-np.clip(m,-1,1))
        E=(np.sin(x)-1+np.sin(a))/T
        total+=np.sum(w[:,None]*w*(cap/2)*((r-l)/2)*np.exp(-E)*force**2/T)
    return total
expected=4*pi**2*integral(lambda x:np.exp(x*x/2),-1,1)
for T in [.005,.001,.0002,.00004]:
    c=dissipation(T)
    r=integral(lambda x:np.exp(-2*np.sin(np.sqrt(T)*x/2)**2/T),-16.,16.)
    j=2*integral(lambda x:(np.sin(T*x)/T)*np.cos(T*x)*x*
                    np.exp(-np.sin(T*x)/T)/(1+np.exp(-np.sin(T*x)/T))**2,0.,50.)
    print('T',T,'scaled trial %.6f resistance %.6f current %.6f'%(c,r,j))
assert abs(c/expected-1)<.02
assert abs(r/np.sqrt(2*pi)-1)<.001 and abs(j-pi**2/3)<.001
print('trial asymptote %.6f'%expected)
