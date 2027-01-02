"""Pressure via x=log density, R=exp(-x/3), b rigid unless specified."""
import numpy as np
from math import comb,log,exp,pi

def coeff(b,n):
    # ((1-z*exp(i theta))*(1-z*exp(-i theta)))**(-6)
    w=np.array([comb(m+n+5,5)*comb(m+5,5)*b**(n+2*m) for m in range(140)])
    return w.sum(),w@(n+2*np.arange(len(w)))

def potential(b,theta,x=0.,alpha=0.):
    r=exp(-x/3)
    s=b*exp(-alpha*x)
    return sum((r*r+s*s-2*r*s*np.cos(theta-i*pi/2))**(-6) for i in range(4))

def tau(b,beta,x=0.,n=8192):
    # Periodic derivative of - (p u')'=p f with zero integral of u'.
    th=np.arange(n)*(2*pi/n)
    p=np.exp(-beta*potential(b,th,x))
    p/=p.mean()
    f=np.sin(2*th)
    f-=np.mean(p*f)
    V=np.mean(f*f*p)
    def primitive(y):
        freq=np.fft.fftfreq(n,1/n)
        yy=np.fft.fft(y)
        yy[0]=yy[n//2]=0.
        freq[0]=1.
        return np.fft.ifft(yy/(1j*freq)).real
    v=primitive(-p*f)
    du=(v-np.mean(v/p)/np.mean(1/p))/p
    u=primitive(du)
    u-=np.mean(p*u)
    H=np.mean(p*f*u)
    assert abs(H-np.mean(p*du**2))<1e-9
    weight=du**2/H-2*f*u/H+f*f/V
    assert abs(np.mean(weight*p))<1e-9
    gap=1.e-5
    W=(potential(b,th,x+gap)-potential(b,th,x-gap))/(2*gap)
    return H/V,np.mean(p*weight*potential(b,th,x)),np.mean(p*weight*W)

for b in (.1,.2,.3,.4,.5):
    D,N=coeff(b,4)
    Einf=8*D
    gamma=4+N/(3*D)
    dk,nk=np.sum([coeff(b,n) for n in range(4,132,8)],axis=0)
    barrier=16*dk
    gammaB=4+nk/(3*dk)
    def height(x,alpha=0.):
        return potential(b,0.,x,alpha)-potential(b,pi/4,x,alpha)
    dx=1.e-5
    assert abs(barrier/height(0.)-1)<1e-10
    assert abs(log(height(dx)/height(-dx))/(2*dx)-gammaB)<1e-7
    assert abs(log(height(dx,1/3)/height(-dx,1/3))/(2*dx)-4)<1e-7
    t0,t1,_=tau(b,0.)
    assert abs(t0-.25)<1e-10 and abs(t1/Einf-1)<1e-10
    beta=4/barrier
    t,d,w=tau(b,beta)
    g=w/d
    fd_x=log(tau(b,beta,dx)[0]/tau(b,beta,-dx)[0])/(2*dx)
    fd_temp=log(tau(b,beta*exp(dx))[0]/tau(b,beta*exp(-dx))[0])/(2*dx)
    assert abs(g-fd_x/fd_temp)<2e-7
    assert abs(t/tau(b,beta,n=4096)[0]-1)<1e-9
    print('b/R, Einf, B, gamma_inf, gamma_B, gamma_at_betaB4',b,
          *(round(float(z),7) for z in (Einf,barrier,gamma,gammaB,g)))
