"""Scale checks with a helix, two nonuniform wave packets and the thermal torque."""
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

def rhs(S,g,h):
    D=(np.roll(S,-1,axis=0)-S)/h
    A=D/(1-g*h*h*(D**2).sum(axis=1,keepdims=True)/4)
    return np.cross(S,(A-np.roll(A,1,axis=0))/h)

def h1(S,h):
    return float(np.sqrt(h*np.sum(S*S)+np.sum(np.diff(S,axis=0,append=S[:1])**2)/h))

for L in (32,64,128):
    h=2*np.pi/L
    x=np.arange(L)*h
    r=.8
    c=.6
    U=np.column_stack((r*np.cos(x),r*np.sin(x),c+0*x))
    T=np.column_stack((-U[:,1],U[:,0],0*x))
    k2=4*np.sin(h/2)**2/h**2
    for g in (0.,.73,1.):
        vel=-c*k2/(1-g*h*h*r*r*k2/4)
        assert np.max(np.abs(rhs(U,g,h)-T*vel))<1e-11

def compare(L,delta,T=.13):
    h=2*np.pi/L
    x=h*np.arange(L)
    y=.38*(np.exp(2*(np.cos(x-2)-1)+2j*x)+np.exp(2*(np.cos(x-4)-1)-2j*x))
    U=np.column_stack((2*y.real,2*y.imag,1-abs(y)**2))/(1+abs(y)**2)[:,None]
    def solve(g):
        result=solve_ivp(lambda t,v:rhs(v.reshape(-1,3),g,h).ravel(),
                         (0,T),U.ravel(),rtol=1e-11,atol=2e-13,method='DOP853',
                         max_step=.42*h*h)
        assert result.success
        return result.y[:,-1].reshape(-1,3)
    return (solve(1)-solve(1-delta))/(delta*h*h)

for delta in (.5,.05):
    vals=[compare(L,delta) for L in (48,96,192)]
    errors=[h1(vals[i]-vals[i+1][::2],2*np.pi/len(vals[i])) for i in (0,1)]
    print("delta",delta,"scaled H1 norms",[round(h1(v,2*np.pi/len(v)),5) for v in vals],
          "successive differences",[round(q,5) for q in errors])
    assert errors[1]<.55*errors[0]

# z = delta tan(theta)^2 for numerical evaluation of the mean.
for delta in (1e-3,1e-6,1e-9):
    f=lambda x:2*max(0,1-delta*np.tan(x)**2)**1.5/(1-delta*np.sin(x)**2)
    coef=quad(f,0,np.arctan(1/np.sqrt(delta)),epsabs=1.e-10)[0]
    z=brentq(lambda z:2*delta*(1-z)**1.5-np.sqrt(z)*(z+delta*(1-z)),0,1,xtol=1e-19)
    print("delta",delta,"scaled mean",round(coef,6),
          "scaled threshold",round(z/delta**(2/3),6))
assert abs(coef-np.pi)<1e-3 and abs(z/delta**(2/3)-2**(2/3))<1e-3
