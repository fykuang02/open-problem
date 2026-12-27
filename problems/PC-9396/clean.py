"""Dimensionless bounds for a clean Heisenberg layer. Check the gate algebra."""
import numpy as np
from itertools import product
from scipy.optimize import brentq
from scipy.integrate import quad

s = .5*np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
Id = np.eye(2)
def lift(A,B,C):return np.kron(np.kron(A,B),C)
def dot(i,j):
    return sum(lift(*(p if k in (i,j) else Id for k in range(3))) for p in s)
def comm(a,b):return a@b-b@a
G=sum(lift(s[a],s[(a+1)%3],s[(a+2)%3])-lift(s[a],s[(a+2)%3],s[(a+1)%3]) for a in range(3))
assert abs(np.linalg.norm(G,2)-np.sqrt(3)/4)<1e-12
assert abs(np.linalg.eigvalsh(dot(0,1)+dot(1,2))[0]+1)<1e-12
# Test the derivative on an SU(2)-invariant AB pair and independent C.
for p in [.5,.75,1.]:
    rho=(np.eye(8)/4-p*dot(0,1))/2
    g=np.trace(rho@dot(0,1)).real
    d=np.trace(rho@ (1j*comm(G,dot(1,2)))).real
    assert abs(abs(d)-abs(g)/2)<1e-12
r=.7
curv=3/8*(5+10*r)
M2=2*11*16*2*(np.sqrt(3)*r/4)**2
print("curvature",curv,"transverse M2 bound",M2)
for temp in (1.5,4.7):
    g0=3/8-temp/240*np.log(2)
    gain=(r*g0/3)**2/(2*curv*9)
    Y=gain/2
    ratio=1/3+1/(3*Y)
    print(f"T={temp:g} g0>={g0:.8f} gain>={gain:.8g} Y>={Y:.8g} Wx/Wy<={ratio:.5f} min_relative_time={1e4/ratio:.5f}")
    for omega in ([1.76086e11*B for B in [.0001,.1]] if temp==1.5 else [2*np.pi*9.1e9]):
        w=omega/(240*1.3092034e11)
        eta=w/4
        cap=ratio*(1+(w*w+M2/Y)/eta**2)
        print(f"w={w:.7g} eta=w/4 upper={cap:.7g}")
def F(x):
    def f(q):
        a=4*np.sin(q/2)**2+1j*x
        return (1/np.sqrt((a+8*.49*np.sin(q/4)**2)*(a+8*.49*np.cos(q/4)**2))).real
    return quad(f,0,np.pi,epsabs=1e-12,epsrel=1e-11)[0]/np.pi
def R(k):return F(1.76086e7/k)/F(1.76086e10/k)
k=brentq(lambda k:R(k)-np.sqrt(1000),1e8,1e10)
print(f"r_rate=0.49 endpoint match k={k:.8g} ratio={R(k):.8g}")
