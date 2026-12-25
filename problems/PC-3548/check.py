"""Periodic PXP, exact spectrum and coherent forward harmonic."""
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.linalg import eigh
from math import comb
for L in [6,8,10,12,14]:
    words=[x for x in range(1<<L)
           if not (x&(x<<1)) and not ((x&1) and (x>>(L-1)))]
    idx={x:j for j,x in enumerate(words)}
    seed=sum(1<<j for j in range(0,L,2))
    J=np.array([(x^seed).bit_count() for x in words])
    n=len(words)
    H=np.zeros((n,n))
    for i,x in enumerate(words):
        for bit in range(L):
            y=x^(1<<bit)
            if y in idx: H[idx[y],i]=1
    A=H*(J[:,None]>J)
    V=np.zeros((n,L+1))
    V[idx[seed],0]=1
    h=[]
    b=[0]
    for j in range(L):
        y=A@V[:,j]
        h.append(np.linalg.norm(y))
        V[:,j+1]=y/h[-1]
        b.append(np.linalg.norm(A.T@V[:,j+1]-h[-1]*V[:,j]))
    h=np.array(h)
    ratios=h/np.sqrt(np.arange(1,L+1)*np.arange(L,0,-1))
    assert ratios.min()>=1/np.sqrt(12)-1.e-10 and ratios.max()<=1+1.e-10
    x=np.linspace(0,2*np.pi,4097)
    def coeff(L):
        return np.array([np.sqrt(comb(L,j))*np.cos(x/2)**(L-j)*np.sin(x/2)**j for j in range(L+1)])
    v=2*ratios@(coeff(L-1)**2)
    t=cumulative_trapezoid(1/v,x,initial=0.)
    T=t[-1]
    omega=2*np.pi/T
    q=np.trapezoid(coeff(L)*np.exp(1j*omega*t),t,axis=1)*(-1j)**np.arange(L+1)/T
    q/=np.linalg.norm(q)
    u=V@q
    leak=np.linalg.norm(q*np.array(b))
    assert np.allclose(leak,np.linalg.norm(H@u-V@(V.T@(H@u))))
    E,U=eigh(H)
    p=U[idx[seed]]**2
    rev=abs(p@np.exp(-1j*T*E))**2
    print("L=%2d T=%.6f F(T)=%.6f q1 seed=%.6f outside=%.6f"%(L,T,rev,abs(q[0])**2,leak))
