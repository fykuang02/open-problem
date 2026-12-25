"""Finite ring checks for the stress identity and the packet recurrence."""
import numpy as np
from scipy.special import k0
rng=np.random.default_rng(1947)
for p in [.013,-.73,.2]:
    m,h=1.23,.81
    P=rng.normal(size=40)
    t=h*p
    exact=((P+t)**2-P**2)*(P+t/2)**2/(2*m)+((P-t)**2-P**2)*(P-t/2)**2/(2*m)
    assert np.max(abs(exact-(3*t*t*P**2/m+t**4/(4*m))))<2e-14

# Periodizing the second derivative compared with the Bessel Fourier modes.
L,a,g=13.,.83,1.4
x=np.linspace(0,L,41)
k=2*np.pi*np.arange(1,301)/L
fourier=-(4*g/L)*np.cos(x[:,None]*k)@(k*k*k0(a*k))
z=x[:,None]+L*np.arange(-10000,10001)
images=g*np.sum((2*z*z-a*a)/(a*a+z*z)**2.5,axis=1)
print("periodization discrepancy %.2e"%max(abs(fourier-images)))
assert max(abs(fourier-images))<2e-10
for R in [16,23,64]:
    coeff=np.maximum(0.,1-abs(np.arange(-R,R+1))/R)/R
    square=np.convolve(coeff,coeff)
    core=square[2*R-R//2:2*R+R//2+1]
    print("Fourier radius",R,"minimum rescaled core",round(R*min(core),7))
    assert min(core)*R>.35
    assert abs(sum(coeff)-1)<1e-10

# Stress-test comparison with the worst positive solution of x_j^2
# = sqrt(j)*(x_(j-1)-x_j)+j^(-2) on an artificial sequence.
v=1.
for j in range(2,20001):
    u=j**.5
    c=u*v+j**(-2)
    v=2*c/(u+(u*u+4*c)**.5)
    assert v<=3/u
print("Recurrence j=20000, sqrt(j)*v = %.6f"%(u*v))
