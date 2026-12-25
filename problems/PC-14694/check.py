"""Direct wavefunction integrals and an independent bath transform."""
from math import exp, expm1, pi, sqrt, cos
import numpy as np
from scipy.integrate import quad

def overlap(x,z,p):
    left=(exp(-0.5*x*x)-exp(-0.5*(x+z)**2))*np.exp(1j*p)
    right=(exp(-0.5*x*x)-exp(-0.5*(x-z)**2))*np.exp(-1j*p)
    return abs((left-right)/2)**2

for z in [0.01,0.3,1,3,9]:
    # Equidistant phase average integrates the three Fourier modes exactly.
    def integ(x):
        return sum(overlap(x,z,p) for p in (0,pi/2,pi,3*pi/2))/4
    val=quad(integ,-z-12,z+12,epsabs=1e-13,epsrel=1e-12)[0]
    exact=-sqrt(pi)*expm1(-z*z/4)
    print(f"hE={z:g}  integrated={val:.12g}  relative error={abs(val/exact-1):.3g}")
    assert abs(val/exact-1)<1.e-10

for r in [0.01,1.,10.,100.]:
    tilted=quad(lambda j: exp(-j+r*expm1(-j)),0,100,points=[.01,.1,1,10])[0]
    assert abs(tilted/(-expm1(-r)/r)-1)<1.e-10
    print(f"t/n={r:g}  scaled tilt={tilted:.10g}  log growth per t={2+np.log(tilted)/r:.9f}")

# Number mixture of coherent states with exponential action gives a
# geometric law P(m) = h/(1+h)^(m+1). Check the semiclassical replacement.
for h in [0.1,0.01,0.001,0.0001]:
    r=0.8
    m=np.arange(int(36/h)+1)
    w=h*np.exp(-(m+1)*np.log1p(h))
    v=np.sum(w*np.exp(r*np.exp(-h*(m+.5))))
    ref=expm1(r)/r
    print(f"h={h:g}  relative bath mark error={abs(v/ref-1):.6g}")
    assert abs(v/ref-1)<h
