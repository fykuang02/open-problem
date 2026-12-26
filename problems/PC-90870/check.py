"""Independent checks of the scalar reduction at theta=1."""
import numpy as np
from scipy.special import lambertw
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

D=12.
def rad(x,c):
    return lambertw(np.exp(c-x*x/2)).real
def rho(x,c):
    r=rad(x,c)
    return r/(1+r)
def integrate(f,a=-D,b=D):
    return quad(f,a,b,epsabs=1e-12,epsrel=1e-12)[0]
c=brentq(lambda z:integrate(lambda x:rho(x,z))-1,-8.,5.,xtol=1e-14)
cdf=solve_ivp(lambda x,v:[rho(x,c),x*rho(x,c)],(-D,D),[0.,0.],
              atol=1.e-14,rtol=2.e-13,dense_output=True,max_step=.05)
def U(x):
    f,h=cdf.sol(x)
    return (2*f-1)*x-2*h
Q=integrate(lambda x:x*x*rho(x,c))
G=integrate(lambda x:U(x)*rho(x,c))
assert abs(Q-G/4-1)<1e-10
e=.5*(1+Q)
thermal=4*Q-G
print('theta=1 c, Q, G, thermal scalar',*(f"{a:.9f}" for a in (c,Q,G,thermal)))

def discrepancy(s):
    n=len(s)
    bounds=np.r_[-D,s,D]
    return sum(integrate(lambda x:(j/n-cdf.sol(x)[0])**2,a,b)
               for j,(a,b) in enumerate(zip(bounds,bounds[1:])))

def test(n):
    rng=np.random.default_rng(n)
    a=(np.arange(n)+.5)/n-.5
    s=np.sort(rng.normal(size=n))+.02+a
    v=rng.normal(size=n)
    E=.5*np.mean(s*s+v*v)
    B=lambda s,v:np.mean((s-a)*v)
    errors=[]
    mixtures=[]
    elapsed=0.
    for i in range(48):
        gap=np.diff(s)
        speed=np.diff(v)
        angle=np.mod(np.arctan2(speed,gap)+np.arccos(1/(n*np.hypot(gap,speed))),2*np.pi)
        # A separating pair has its decreasing contact at a later root.
        j=angle.argmin()
        dt=angle[j]
        assert dt>1.e-10
        t=dt*.57
        q=s*np.cos(t)+v*np.sin(t)
        w=v*np.cos(t)-s*np.sin(t)
        direct=discrepancy(q)
        derivative=np.mean(w*w-(q-a)*q)
        pred=thermal-np.mean(4*q*q-U(q))+4*(E-e)-2*derivative
        errors.append(abs(pred-direct))
        mixtures.append(direct)
        s,v=s*np.cos(dt)+v*np.sin(dt),v*np.cos(dt)-s*np.sin(dt)
        old=B(s,v)
        assert abs(s[j+1]-s[j]-1/n)<1.e-10 and v[j]>v[j+1]
        v[j],v[j+1]=v[j+1],v[j]
        assert abs(B(s,v)-old)<1.e-10
        elapsed+=dt
    assert max(errors)<1.e-9
    print(f"N={n} impacts=48 elapsed={elapsed:.7f} mean spatial discrepancy={np.mean(mixtures):.8f} residual below 1e-9")

for n in (4,7,13):test(n)
