"""Independent checks on the spatial moments and linear comparison integral."""
import os
for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name]="1"
import numpy as np
from math import sqrt, tanh, exp, pi
from scipy.integrate import quad
from scipy.special import j0

def rho(T):
    return 1/tanh(1/T)-T

# Direct single-bond quadrature. At a corner, conditioning on its middle
# spin makes the two bond currents independent and centered.
for T in (1.0,.33,.1,.03):
    def mean(f):
        return quad(lambda z:f(z)*exp((z-1)/T),-1,1,epsabs=1e-14)[0]/(T*(1-exp(-2/T)))
    r=rho(T)
    v=mean(lambda z:1-z*z)
    assert abs(mean(lambda z:z)-r)<2e-12
    assert abs(v-2*T*r)<2e-12
    assert abs(mean(lambda z:2-2*z)-(2-2*r))<2e-12
    print(f"T={T:.2f} rho={r:.9f} bond_current_second_moment={v:.9f}")

# Fixed R and T -> 0. The integral after division by T has derivative
# 2*sin(2t)*J0(2t), by differentiating the Fourier integral.
def reference(t):
    return quad(lambda s:2*np.sin(2*s)*j0(2*s),0,t,limit=1000,epsabs=1e-11)[0]

for t in (.3,1.,5.,40.):
    def cost(k):
        w=4*np.sin(.5*k)**2
        return 4*np.sin(.5*t*w)**2/w if w else 0.
    value=quad(cost,0,pi,limit=500,epsabs=1e-11)[0]/pi
    assert abs(value-reference(t))<2e-10
    print(f"t={t:g} small-T coefficient at fixed time in the linear integral={value:.8f}")

def integral(R,N):
    T=1/R**2
    r=rho(T)
    k=np.arange(N//2+1)*(2*pi/N)
    w=4*np.sin(k/2)**2
    K=(1-r)*(1+r)/((1-r)**2+r*w)
    y=K*2*np.sin(.5*R**2*w)**2
    return (2*y.sum()-y[0]-y[-1])/N/(T*R)
print("Frozen spin-wave integral divided by T R along T=R^-2")
for R in (4,8,16,32,64,128,256):
    N=max(2048,32*R**2)
    x=integral(R,N)
    assert abs(x-integral(R,N//2))<1e-9
    print(f"R={R:3d} t={R**2:5d} ratio={x:.8f}")
print("Continuum coefficient %.10f and inverse square %.10f"%(sqrt(2/pi),pi/2))
print("These are quadratures for the linear comparison, not nonlinear time evolution.")
