"""Finite checks of the spectral obstruction and the action-space Born coefficient."""
import math
import numpy as np

def mask(q):
    # Points of the plane over F_q.  x^3-a is irreducible.
    assert q%3==1 and all(q%p for p in range(2,math.isqrt(q)+1))
    a=next(a for a in range(2,q) if pow(a,(q-1)//3,q)!=1)
    N=q*q+q+1
    for b in range(1,q):
        x,y,z=1,0,0
        points=[]
        for j in range(N):
            if x==0:points.append(j)
            x,y,z=(b*x+a*z)%q,(x+b*y)%q,(y+b*z)%q
            if y==z==0:break
        if j==N-1:break
    assert x and y==z==0 and len(points)==q+1
    s=np.zeros(N)
    s[points]=1
    powers=abs(np.fft.fft(s))**2
    assert np.max(abs(powers[1:]-q))<1.e-7
    return s

def fraction(w):
    p=w[w>0]/w.sum()
    return np.exp(-sum(p*np.log(p)))/(len(w)-1)

def example(q,h,b,A,P,steps):
    s=mask(q)
    n=len(s)
    f=abs(np.fft.fftfreq(n))
    t=s.copy()
    for j in range(1,h+1):t*=1-np.roll(s,j)
    mult=np.maximum(1-f/b,0.)/b
    mult[0]=0.
    r=-A*np.fft.ifft(np.fft.fft(t)*mult).real
    p=np.zeros(n)
    assert abs(r.mean())<1.e-10
    def spec():
        w=(abs(np.fft.fft(r)/P)**2+abs(np.fft.fft(p))**2)/n
        w[0]=0.
        return w
    w0=spec()
    assert np.sum(w0[f>b])<1.e-22*w0.sum()
    A=A*(1-t.mean()/b)
    ea=np.exp(-A)
    # Positive eta chosen such that g=10^-4.
    eps0=np.mean(np.exp(-r-A)+ea*(r-1))
    eta=ea*(2.e-4/(eps0+math.sqrt(eps0**2+1.e-4*ea*ea*np.mean(r**4))))
    def accel():
        F=np.exp(-r-A)-ea-ea*eta*r**3
        return np.roll(F,1)-F
    imp=accel()
    ideal=np.roll(s,1)-s
    def energy():
        return np.mean(.5*p*p*(P*P*ea)+np.exp(-r-A)+ea*(r-1+eta*r**4/4))
    en=energy()
    assert abs(en*eta/ea-1.e-4)<1.e-10
    w=.5*w0
    dt=1./steps
    for j in range(steps):
        p+=.5*dt*accel()
        r+=dt*(P*P*ea)*(np.roll(p,-1)-p)
        p+=.5*dt*accel()
        w+=spec()*(.5 if j==steps-1 else 1.)
    diff=abs(energy()/en-1)
    assert diff<1.e-5 and abs(p.mean())<1.e-10
    assert fraction(w0)<.5<fraction(w)
    repeated=np.zeros(3*n)
    repeated[::3]=3*w
    assert fraction(repeated)<1/3
    print('N',n,'retained',int(sum(t)),'impulse error',round(np.linalg.norm(imp-ideal)/np.linalg.norm(ideal),5))
    print('fractions',*(round(fraction(a),6) for a in [w0,w,repeated,abs(np.fft.fft(ideal))**2]))
    return fraction(w)
# Exact identities for the two partitions of a six-leg Toda vertex.
from itertools import combinations
from fractions import Fraction as F

# A pair represents cos X and sin X / sqrt(3).
def mul(a,b):
    return (a[0]*b[0]-3*a[1]*b[1], a[0]*b[1]+a[1]*b[0])
def bar(a):
    return a[0],-a[1]

def vertex(t):
    d=1+3*t*t
    x=((1-3*t*t)/d,2*t/d)
    u=(F(1,2),F(1,2))
    y,z=mul(u,bar(x)),mul(u,x)
    h=[x,bar(x),y,bar(y),z,bar(z)]
    # frequencies divided by 2 sqrt(3)
    f=[x[1],x[1],y[1],y[1],-z[1],-z[1]]
    assert sum(f)==0
    def R(S):
        r=(F(1),F(0))
        for j in S:r=mul(r,h[j])
        a=r[1]**2
        if not a:return 0
        return a/(a-sum(f[j] for j in S)**2)
    P={p:R(p) for p in combinations(range(6),2)}
    A=sum(R(S)*(sum(P[p] for p in combinations(S,2))-1) for S in combinations(range(6),3))
    B=sum(P[p]*P[q] for p,q in combinations(P,2) if set(p).isdisjoint(q))
    w=mul(mul(x,x),x)
    assert A==4+F(9,3*w[1]**2)
    assert B==-F(9*w[0]**2,3*w[1]**2)
    return A+B

for i in range(1,374):
    assert vertex(F(i,4000))==13
print('373 exact rational tests certify both terms and vertex factor 13')

# Compare the triangular autocovariance with the finite-time square amplitude.
L=3.7
p,w=np.polynomial.legendre.leggauss(40)
x=L*(1+p)/2
for gap in [0.,1.e-8,.33,1.3,-4.]:
    a=.5*np.dot(w,(L-x)*np.cos(x*gap))
    b=.5*L*abs(.5*np.dot(w,np.exp(1j*x*gap)))**2
    c=.5*L*np.sinc(L*gap/(2*np.pi))**2
    assert max(abs(a-c),abs(b-c))<1.e-13
print('five gaps including resonance agree with the one-window rate')
for args in [(127,14,.20,20.,560.),(337,120,.05,430.,430.**3)]:
    a=example(*args,8)
    b=example(*args,16)
    assert abs(a-b)<1.e-3
    print('change upon halving step',round(abs(a-b),7))

# Section 5. Independent verification on random flat-band momenta.
def random_band(N,energy,u,eta,steps,seed):
    rng=np.random.default_rng(seed)
    freq=np.arange(N//2+1)/N
    band=(freq>0)&(freq<.25-u**8)
    active=2*int(sum(band))
    spec=np.zeros(len(freq),dtype=complex)
    spec[band]=np.sqrt(2*energy*N/active)*np.exp(2j*np.pi*rng.random(sum(band)))
    p=np.fft.irfft(spec,norm='ortho')
    r=np.zeros(N)
    assert abs(np.mean(p*p)/2-energy)<1.e-11
    def velocity(P):return np.roll(P,-1)-P
    def force(R):
        f=np.expm1(-R)-eta*R**3
        return np.roll(f,1)-f
    def spectral(x):return np.fft.rfft(x,norm='ortho')
    y=velocity(p)**2
    coeff=spectral(np.roll(y,1)-y)/6
    out=(freq>.30)&(freq<.32)
    assert np.mean(abs(coeff[out])**2)>1.e-3
    averaged=np.zeros(len(freq))
    dt=u/steps
    def values(p,r):return (abs(spectral(p))**2+abs(spectral(r))**2)/(2*energy)
    averaged+=values(p,r)
    for it in range(steps):
        a,b=force(r),velocity(p)
        c,d=force(r+dt*b/2),velocity(p+dt*a/2)
        e,f=force(r+dt*d/2),velocity(p+dt*c/2)
        l,m=force(r+dt*f),velocity(p+dt*e)
        p,r=p+(dt/6)*(a+2*c+2*e+l),r+(dt/6)*(b+2*d+2*f+m)
        averaged+=values(p,r)*(1 if it+1==steps else 4 if it%2==0 else 2)
        if it==0:
            rel=np.linalg.norm(spectral(p)[out]/dt**3-coeff[out])/np.linalg.norm(coeff[out])
            assert rel<.01
    weights=np.r_[averaged[1:],averaged[1:-1][::-1]]
    weights/=weights.sum()
    exact=np.mean(.5*p*p+np.expm1(-r)+r+eta*r**4/4)
    assert abs(exact-energy)<1.e-7
    frac=np.exp(-np.sum(weights*np.log(weights+1.e-300)))/(N-1)
    print('flat band',N,'steps',steps,'initial %.9f fraction %.9f Taylor error %.4g'%(active/(N-1),frac,rel))
    return frac
coarse=random_band(131072,2.,.22,.0001,24,6270)
fine=random_band(131072,2.,.22,.0001,48,6270)
assert coarse>.5 and fine>.5 and abs(coarse-fine)<1.e-8
