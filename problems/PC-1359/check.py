"""Exact limiting amplitudes and an auxiliary floating spectral check."""
from fractions import Fraction as F
import numpy as np
from scipy.linalg import eigh_tridiagonal

ys = [F(3,5),F(4,5),F(19,20)]
def passage(y):
    p = 1/(1+y**3)
    return (p+(1-p)/4)*F(2,3)
def amplitude(y):
    Q=2*y
    return (1-1/Q)*(1-F(1,4)/Q)/((1+y**3)*(1-F(1,2)/Q)**2)

m = list(map(passage,ys))
a = list(map(amplitude,ys))
assert m[0]>m[1]>m[2] and a[0]<a[2]<a[1]
for y,m0,a0 in zip(ys,m,a):
    print("y =",y," passage/N ->",m0," A ->",a0)

r = 0.5
b = (1/8)**3
Z = 1+(1+b)/3
tau = 0.05
for N in (32,128,384):
    diag = np.r_[1., np.full(N-1,1.25), .25+b, np.full(N-1,5.), 4.]
    off = np.r_[np.full(N,-.5), -2*b**.5, np.full(N-1,-2.)]
    ev,U = eigh_tridiagonal(diag,off)
    assert abs(ev[0]) < 1.e-12
    def weights(y):
        z = (2*y)**np.arange(1,N+1)
        w = np.r_[z[::-1],1.,y**3*z]
        return w/w.sum()
    pi = weights(1/8)
    scale = sum(j*j*np.exp(-2*r*np.pi**2*(j*j-1)*tau)
                for j in range(1,51))*2*np.pi**2*Z/(1-r)**2
    out=[]
    fixed=[]
    for y,A in zip(ys,a):
        w=weights(float(y))
        proj = (r**N*(w-pi)/np.sqrt(pi)) @ U[:,1:]
        fixed.append((proj**2) @ np.exp(-2*(ev[1:]-ev[1])*100.0))
        profile = N**3*(proj**2) @ np.exp(-2*(ev[1:]-ev[1])*tau*N*N)
        out.append(profile/(scale*float(A)**2))
    print("N =",N," scaled profile / limit", " ".join("%.7f"%z for z in out))
    print("at t = 100 normalized by the coolest distance", " ".join("%.6f"%(z/fixed[0]) for z in fixed))
assert max(abs(np.array(out)-1))<.05
