"""Finite-size energy diagnostics only. Density is one."""
import numpy as np
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss
pi=np.pi
y,w=leggauss(96)
def kernel(d):return 2*c/(c*c+d*d)
def solve(Q):
    z=Q*y
    A=np.eye(len(z))-kernel(z[:,None]-z)*Q*w/(2*pi)
    U=np.linalg.solve(A,np.column_stack((np.ones_like(z),2*z)))
    return Q*w@U[:,0]/(2*pi)-1,U
def parameters():
    Q=brentq(lambda q:solve(q)[0],.0001,4,xtol=1e-14)
    U=solve(Q)[1]
    d=Q-Q*y
    Z,F=[1.,2*Q]+(Q*w*kernel(d))@U/(2*pi)
    Zp,Fp=[0.,2.]+(Q*w*kernel(d)*(-2*d)/(c*c+d*d))@U/(2*pi)
    assert abs(F*Z-2*pi)<1e-10
    return F/Z,(Fp-F*Zp/Z)/Z**2
def energy(I):
    L=len(I)
    a=2*pi*I/L
    for step in range(15):
        d=a[:,None]-a
        R=L*a+2*np.arctan(d/c).sum(1)-2*pi*I
        if abs(R).max()<1.e-11:break
        K=kernel(d)
        a-=np.linalg.solve(np.diag(L+K.sum(1))-K,R)
    assert abs(R).max()<1e-10
    return a@a
for c in (1.,4.,15.):
    v,g=parameters()
    print(f'c={c:g} sound={v:.7f} derivative={g:.7f}')
    errors=[]
    m=3
    for N in (24,48,96,192):
        I=np.arange(N)-(N-1)/2
        E=energy(I)
        vals=[]
        for l in range(m):
            t=I.copy()
            t[N-1-l]+=m
            vals.append(abs((energy(t)-E-2*pi*m*v/N)*(N/(2*pi))**2
                            -g*m*(m-2*l-1)/2))
        errors.append(max(vals))
        print(f'N={N} max scaled curvature error={max(vals):.6f}')
    assert errors[-1]<.25*errors[0]
