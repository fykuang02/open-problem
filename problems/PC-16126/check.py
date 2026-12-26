"""Independent pulse propagation, threshold enclosures and inter-cell correlation."""
from fractions import Fraction as Q
from math import factorial, pi, sqrt
import numpy as np
from scipy.special import roots_hermitenorm, jv

K,s,sigma,A=4.,1.,.25,1.

def rational_check():
    # |x|<=6. Lagrange errors for sin(-) and exp(-nonnegative) below 10^-18.
    assert Q(6**51,factorial(51))<Q(1,10**18)
    def expneg(x):
        return sum((-x)**j/factorial(j) for j in range(51))
    def sine(x):
        return sum((-1)**j*x**(2*j+1)/factorial(2*j+1) for j in range(25))
    def jone(y):
        return sum((-1)**j*y**(2*j+1)/(factorial(j)*factorial(j+1)) for j in range(11))
    assert Q(1,factorial(11)*factorial(12))<Q(1,10**16)
    # Propagate sin uncertainty via |d J1(x)/dx|<=1 from the Fourier coefficient.
    eps=Q(1,10**13)
    for m in (711,712,780):
        u=Q(m,1000)
        y=abs(sine(8*u))
        c=expneg(8*u*u+Q(1,2))
        assert y+eps<Q(57,100)
        a=2*jone(y)*c
        C=c+eps
        tail=2*C**4/(1-C**5)
        print('u %.3f  d=1 amplitude %.9f  higher bound %.2e'%(u,a,float(tail)))
        if m==711: assert a-eps-tail>Q(101,10000)
        if m==712: assert a+eps+tail<Q(995,100000)
        if m==780: assert 2*C/(1-C**3)<Q(94,10000)
    assert sum(Q(8**j,factorial(j)) for j in range(21))>Q(100000,34)

def direct(x,t,R):
    # Quadrature of the oscillator Weyl characteristic after phase imprint.
    w=s/R
    c=np.cos(w*t)
    D=np.sin(w*t)/w
    a=np.sqrt(sigma**2+s**2*D**2)
    u,W=roots_hermitenorm(4096)
    W=W/np.sqrt(2*np.pi)
    keep=(abs(u)<11)
    u,W=u[keep],W[keep]
    X=R*u[:,None]
    k=u[None,:]/a
    phase=k*(x-c*X)-2*A*np.sin(K*X)*np.sin(K*k*D/2)
    return R/a*(W@np.cos(phase)@W)

n=np.arange(-18,19)
b=(-1j)**n*jv(n,A)
def bands(x,t,R):
    w=s/R
    c=np.cos(w*t)
    D=np.sin(w*t)/w
    S2=R**2+sigma**2
    r=R**2/S2
    d=n[:,None]-n
    y=x-(n[:,None]+n)*(K*D/2)
    q=K**2*(s**2*D**2+sigma**2*r*c**2)/2
    entries=np.sqrt(r)*b[:,None]*b.conj()*np.exp(-y*y/(2*S2)-d*d*q+1j*d*K*c*r*y)
    return entries.real.sum(),entries.trace().real

if __name__=='__main__':
    rational_check()
    errors=[]
    for t in (.4,.711,.9,pi,2*pi-.711):
        for x in (-.7,.05,1.9):
            value=direct(x,t,2.)
            analytic,_=bands(x,t,2.)
            errors.append(abs(value-analytic))
    assert max(errors)<1e-10
    print('Direct oscillator Weyl quadrature vs band formula: 15 checks below 1e-10')
    for u in [.711,.712]:
        for R in [100.,400.,1600.]:
            micro,pred=bands(0,u,R)
            print('u %.3f R %d center error %.9f'%(u,R,abs(micro-pred)/np.sqrt(R*R/(R*R+sigma*sigma))))
    lam=sum(b[1:]*b[:-1].conj()*np.exp(-.5*(n[:-1]*K/s)**2))
    cov=-abs(lam)**2/np.sqrt(1+4*s*s*sigma*sigma)
    print('quarter period normalized cross covariance %.9f'%cov)
    assert cov<-.096
