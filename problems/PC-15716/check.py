"""Finite tests of the SGR wall law. Run with NumPy."""
from math import gamma, tanh
import numpy as np

def nodes(n):
    t, w = np.polynomial.legendre.leggauss(n)
    return (1+t)/2, w/2

u, wu = nodes(56)
t, wt = nodes(80)
v, wv = nodes(16)
s, ws = np.polynomial.laguerre.laggauss(22)

def phi(y, x):
    return np.sum(wu*np.exp(((y[...,None]*u)**2)/(2*x)), axis=-1)

def A(x):
    # Subtract the exact endpoint singularity and integrate the smooth tail.
    m = t**3
    r = np.expm1(-x*np.log(phi(m, x)))
    b = 1+15*t
    h = (b*phi(b,x))**(-x)
    return np.array([gamma(1+x)*(1/(1+j-x)
        + np.sum(wt*(3*t**2*m**(j-x)*r+15*b**j*h))) for j in (0,1)])

def Y(x):
    a,b=A(x)
    return b/a

xc, gap, H, b, a = .72, .09, 1.1, .25, 1.4
sig = Y(xc)
p = 1/(1-xc)
T = tanh(H)
def R(x):
    return (sig/Y(x)-1)*(1-x)/x

step=2e-5
r1=(R(xc+step)-R(xc-step))/(2*step)
r2=(R(xc+step)+R(xc-step))/(2*step**2)
kc = (b+T)/r1
C = (A(xc)[0]*r1)**p
assert r1>0 and r2<0
print("sigma, R', R''/2, critical coupling, shear coefficient",
      *(round(e,7) for e in (sig,r1,r2,kc,C)))

def rates(x):
    if x <= xc:
        return np.zeros(2)
    h0,h1=A(x)
    def B(j,g):
        d=j+1-x
        l=g*v[:,None]**(1/d)*s
        return x/d*np.sum(wv[:,None]*(ws*s**j)*np.exp(-s*(phi(l,x)-1)))
    # Solve the renewal integrals after separating the q > 1 correction.
    g=0.
    for _ in range(5):
        z=(sig*h0-h1)/(sig*B(0,g)-g*B(1,g))
        g=z**(1/(1-x))
    d=h0-z*B(0,g)
    assert abs((h1-g*z*B(1,g))/d-sig)<2e-13
    return np.array([g,z/d])

ell=.45
def counted_per_shear(x,g,J):
    z=ell*phi(np.array(ell),x)/g
    # t=q^x in the incomplete gamma integral, truncate q at 60
    end=min(z,60)**x
    return (J/g)*z**(-x)*end*np.sum(wt*np.exp(-(end*t)**(1/x)))

D=gamma(1+xc)*(ell*phi(np.array(ell),xc))**(-xc)/A(xc)[0]

def shoot(w):
    # Start at the join with the arrested interior. Distance increases wallward.
    def rhs(y):
        g,J=rates(y[0])
        return np.array([y[1],y[0]-xc+gap-2*a*sig*g,g,J])
    y=np.array([xc,gap*tanh(H-w),0.,0.])
    dt=w/16
    for _ in range(16):
        k1=rhs(y)
        k2=rhs(y+k1*(dt/2))
        k3=rhs(y+k2*(dt/2))
        k4=rhs(y+k3*dt)
        y+=dt/6*(k1+2*k2+2*k3+k4)
    x,d,V,N=y
    delta=x-xc
    g,J=rates(x)
    dh=d+b*(gap+delta)-kc*J-(T+b)*gap
    return np.array([delta/(gap*T*w),g/(C*delta**p),
                     (J-r1*delta)/(r2*delta**2),dh/(-kc*r2*delta**2),
                     V*(p+1)*gap*T/(C*delta**(p+1)),2*gap*T*N/(r1*delta**2),
                     counted_per_shear(x,g,J)/D])

print("width and ratios for depth law, shear, quadratic jump term, critical offset, speed, total jumps, filtered jumps per shear")
for w in (.08,.02,.005,.00125):
    ratios=shoot(w)
    print(w,*(round(k,6) for k in ratios))
assert max(abs(ratios-1))<.04
