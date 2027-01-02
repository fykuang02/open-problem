"""Poisson-kernel, T=0 order and asymptotic susceptibility tests."""
import numpy as np
from math import sqrt,log,pi
# r=tan(t) for width one, radial weight sin(t)dt
x,w=np.polynomial.legendre.leggauss(180)
t=(1+x)*pi/4
r=np.tan(t)
weights=(w*pi/4)*np.sin(t)
theta=np.arange(560)*2*pi/560
for H,Z in [(0.4,.35),(2.,.9),(1.6,1.5)]:
    R=sqrt(H**2+(Z+1)**2)
    v=H+r[:,None]*np.cos(theta)
    energy=np.sqrt(v*v+(r[:,None]*np.sin(theta))**2+Z*Z)
    m=weights@np.mean(v/energy,axis=1)
    z=weights@np.mean(Z/energy,axis=1)
    assert abs(m/H-(R+Z)/(R*(R+Z+1)))<1e-10
    assert abs(z-Z/R)<1e-10
    print("fields",H,Z,"Q and dipole",m,z)

# K=1.6, Gamma=1
K=1.6
j1=2*K*K/(2*K-1)
j2=K+1
assert abs(j2-j1-(K-1)/(2*K-1))<1e-12
J=(j1+j2)/2
Z=K/(J-K)-K
H=sqrt(K**2-(Z+1)**2)
assert Z>0 and H>0 and abs(1/J-(K+Z)/(K*(K+Z+1)))<1e-12
print("mixed interval",j1,j2,"midpoint moments",H/J,Z/K)
# test small-T losses by integrating after subtracting T=0
u=12*(x+1)
a=12*w*(1-np.tanh(u))
cz=log(2)
ch=9*1.202056903159594/16
for T in [.1,.02,.004,.0008]:
    az=a@(1+u*u*T*T)**(-1.5)
    ah=1.5*a@(u*u*(1+u*u*T*T)**(-2.5))
    print("T, scaled inverse-width losses",T,az,ah)
assert abs(az-cz)<2e-6 and abs(ah-ch)<6e-6
