"""First quartic-window level. Continuum sine basis vs exact odd lattice band."""
import numpy as np
from scipy.linalg import eigh
from scipy.fft import dst

def continuum(g,b,R,M):
    r=np.sqrt(1-g*g)
    i=np.arange(1,M+1,dtype=float)
    k=np.pi*i/R
    def q(j):
        return (((-1.)**j)-1)/np.where(j==0,1.,j*j)
    V=R/np.pi**2*(q(i[:,None]-i)-q(i[:,None]+i))
    H=V+np.diag(R/2+g*g/(2*r)*k**4-g*b*k**2)
    lam,v=eigh(H,subset_by_index=[0,0])
    T=3*g**2*b*b/(4*r)*k**2 + g*(1-16*g*g)*b/(12*r*r)*k**4 + g*g*(7*g*g-1)/(12*r**3)*k**6
    return lam[0],v[:,0]**2@T

def lattice(g,b,R,m):
    s=R/m
    q=np.arccos(g)+b*s*s/2
    p=np.pi*np.arange(1,m)/m
    w=lambda z:2*np.sqrt(1+g*g-2*g*np.cos(z))
    t=(w(q+p)+w(q-p)-2*w(q))/s**4
    H=dst(dst(np.diag(t),type=1,norm="ortho"),axis=0,type=1,norm="ortho")
    H+=np.diag(s*np.arange(1,m))
    return s,eigh(H,subset_by_index=[0,0],eigvals_only=True)[0]

for g,b in [(0.6,0.),(0.32,0.),(1/np.sqrt(7),0.),(0.6,0.55),(0.6,-0.4)]:
    R=18
    u,v=continuum(g,b,R,135)
    u2,v2=continuum(g,b,20,184)
    assert abs(u-u2)<1e-7 and abs(v-v2)<1e-6
    print(f"g={g:.7f} b={b:.3f}  lambda={u:.8f}  predicted C={v:.8f}")
    for m in (90,180,360):
        s,z=lattice(g,b,R,m)
        print(f"s={s:.3f}  extracted C={(z-u)/s**2:.8f}  residual/s^4={(z-u-s*s*v)/s**4:.6f}")
    assert abs((z-u)/s**2-v)<0.004
print("Numerical comparison on the odd two-wall model only.")
