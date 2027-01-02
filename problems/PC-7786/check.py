"""Two Fourier variations of the discrete align-then-stream map."""
import numpy as np
from math import pi,sin,cos,sqrt
h=pi/3
v=.77
u=sin(h)/h
w=sin(2*h)/(2*h)
a=v*u
b=v*(1-w)/(2*u)
c=v*w/u
x,q=np.polynomial.legendre.leggauss(52)
x=x*h
q=q/2
def modes(s):
    d=sqrt((a-c)**2+4*a*b*s*s)
    lam=(a+c+d)/2
    r=np.array([1.,b*s/(lam-c)])
    l=np.array([1.,a*s/(lam-c)])
    l=l/(l@r)
    gamma=r[1]*s*(a*(lam-c)+c*(lam-a)-2*a*b)/d
    red=l[1]*s*r[1]**2 # unit quadratic vertex
    # Check characteristic derivative directly by perturbing a background.
    def eig(e):
        A=cos(e*r[1])+s*sin(e*r[1])
        B=-sin(e*r[1])+s*cos(e*r[1])
        M=np.array([[a*A,a*(1+e)*B],[b*B/(1+e),c*A]])
        return np.linalg.eigvals(M).max()
    assert abs((eig(.00001)-eig(-.00001))/.00002-gamma)<5e-10
    return lam,r,l,gamma,red
def mapdata(s,k):
    # Unit disk filter by the power series for 2 J_1(z)/z.
    t=1.
    filt=1.
    for j in range(1,13):
        t*=-k*k*(1+s*s)/(4*j*(j+1))
        filt+=t
    C,S=np.cos(x),np.sin(x)
    base=np.array([1+0*C,C,S])
    der=np.array([0*C,-S,C])
    sec=np.array([0*C,-C,-S])
    phase=q*np.exp(-1j*v*k*(C+s*S))
    p=-1j*v*k*(-S+s*C)
    j=1j*v*k*(C+s*S)
    F=base@phase
    Fp=(der+base*p)@phase
    Fpp=(sec+2*der*p+base*(j+p*p))@phase
    return np.stack([F,Fp],axis=1),Fp,Fpp,filt
def run(s,n):
    k=1/n
    lam,f,l,gamma,red=modes(s)
    D,_,_,K=mapdata(s,k)
    E,P,H,J=mapdata(s,2*k)
    g=np.zeros(2,dtype=complex)
    for _ in range(n):
        m=D@f
        d=E@g+P*f[0]*f[1]+.5*H*f[1]**2
        f=np.array([m[0],K*m[2]/u])
        g=np.array([d[0],J*d[2]/u-K**2*m[1]*m[2]/(u*u)])
    return 1j*(l@g)*np.exp(2j*lam)
for s in [.2,.05,.01,.002]:
    lam,r,l,true,reduced=modes(s)
    print("s, Gamma/s^2, reduced/s^4",s,true/s**2,reduced/s**4)
assert abs(true/s**2+v*v*(1-u*u)*b/(a-c)**2)<.0002
for s in [.22,.51,1.]:
    true=modes(s)[3]
    errs=[abs(run(s,n)-true) for n in [60,240,960,3840]]
    assert all(3.5<x/y<4.5 for x,y in zip(errs,errs[1:]))
    print("s, predicted coefficient, errors at 60,240,960,3840",s,true,errs)
