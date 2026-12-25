import numpy as np
from numpy.polynomial.legendre import leggauss
from math import e,pi
rho=2*e-5
chi=(1+rho)/(1-rho)
print(f'chi={chi:.9f} count={2*chi/3:.9f} crossing={16*chi/(9*pi):.9f}')
def pulse(s,t):
    A,B=np.cosh(s),np.sinh(s)
    T=B/(A-np.cos(t))
    z=np.exp(-s+1j*t)
    i=np.arange(-240,241)
    def sample(u):
        X=s*(i-.25)-u*B*np.sin(t)
        h=t*(i-.25)+u*(A*np.cos(t)-1)
        a=1/np.cosh(X)
        b=1/np.cosh(X+s)
        p=T*np.exp(1j*h)*(a-np.exp(1j*t)*b)
        return np.array([p.real,p.imag,1-B*T*a*b]).T
    V=sample(0)
    assert np.max(abs((V**2).sum(1)-1))<2.e-12
    assert abs(sum(1-V[:,2])-2*T)<1.e-11
    d=1.e-5
    deriv=(sample(d)-sample(-d))/(2*d)
    rhs=sum(np.cross(V,y)/(1+(V*y).sum(1))[:,None]
            for y in [np.roll(V,h,axis=0) for h in (-1,1)])
    assert np.max(abs(deriv-rhs))<1.e-8
    v=np.array([1,0])
    for x,y,w in V:
        v=((1+z)*np.eye(2)+(1-z)*np.array([[w,x-1j*y],[x+1j*y,-w]]))@v/2
    assert abs(v[0])<1.e-11
    print(f's={s:.2f} theta={t:.2f} unit, equation, deficit and zero pass')
for a,b in ((.25,.3),(.4,-.65),(.8,1.4),(.32,0.)):pulse(a,b)
y,w=leggauss(60)
def potential(s):
    t=np.tanh(s)
    u=(y+t)/(1+t*y)
    v=np.sqrt(1-u**2)
    K=np.zeros((len(y),len(y)))
    for b in 2*pi*np.arange(32)/32:
        p=(1+np.outer(u,y)+np.cos(b)*np.outer(v,np.sqrt(1-y*y)))/2
        K+=p*np.exp(p)*w/64
    assert np.max(abs(K.sum(1)-1))<5.e-14
    a=w/2
    for _ in range(75):a=a@K
    assert np.max(abs(a@K-a))<2.e-14
    return a@np.log(np.cosh(s)+np.sinh(s)*y)/2-s/2
for d in (.05,.02,.005,.001):
    est=(potential(d)+potential(-d))/d**2
    print(f'step={d:g} curvature={est:.7f} exact={chi/3:.7f}')
assert abs(est-chi/3)<1.e-5
