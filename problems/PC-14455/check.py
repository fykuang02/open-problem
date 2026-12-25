"""Finite spin trace vs Wick reduction, then a high-precision real-axis check."""
import numpy as np
import mpmath as mp

def site(P,j,n):
    return np.kron(np.kron(np.eye(2**j),P),np.eye(2**(n-j-1)))

def compare_spins(n,beta,t,j,k):
    paulis=(np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1]))
    X,Y,Z=([site(P,i,n) for i in range(n)] for P in paulis)
    H=sum(Y[i]@X[i+1]-X[i]@Y[i+1] for i in range(n-1))/2
    E,V=np.linalg.eigh(H)
    rho=np.exp(-beta*E)
    y=(V*(rho/rho.sum())**.25)@V.conj().T
    U=(V*np.exp(-1j*t*E))@V.conj().T
    A=y@U.conj().T@Z[j]@U@y@Z[k]
    spin=np.trace(A@A)
    K=np.diag(np.ones(n-1),1)-np.diag(np.ones(n-1),-1)
    w,Q=np.linalg.eigh(1j*K)
    def kernel(tau,time):
        return (Q*(2*np.exp(-(tau+1j*time)*w)/(1+np.exp(-beta*w))))@Q.conj().T
    C=kernel(beta/4,t)[j,k]
    d=kernel(beta/2,0)
    pred=(2*np.real(C*C)-d[j,j]*d[k,k])**2
    err=abs(pred-spin)
    print(f"N={n} beta={beta} x={k-j} spin F={spin.real:.10f} error={err:.3g}")
    assert err<1.e-11

for b in [0.4,1.3,4.]:
    compare_spins(6,b,1.7,1,4)
    compare_spins(5,b,.8,1,3)

mp.mp.dps=75
beta=mp.mpf(4)
a=mp.pi/(2*beta)
u1,u3=mp.asinh(a),mp.asinh(3*a)
vc=8*a/(u3-u1)
offset=mp.log(mp.cosh(u3)/mp.cosh(u1))/(u3-u1)
print("v1, v3, vc, limiting offset",
      *(mp.nstr(z,12) for z in (2*mp.cosh(u1),2*mp.cosh(u3),vc,offset)))

def test_grid(n):
    grid=[]
    for j in range(n):
        k=2*mp.pi*j/n
        sn=mp.sin(k)
        w=1/(mp.cosh(beta*sn/2)-1j*mp.sinh(beta*sn/2))
        grid.append((k,sn,w))
    out=[]
    for x in [55,95,145]:
        for delta in [offset/2,(1+offset)/2]:
            t=(x+delta)/vc
            value=mp.fsum(mp.re(mp.exp(1j*(x*k-2*t*sn))*w) for k,sn,w in grid)/n
            value*=mp.exp(x*u1+2*a*t)*beta*mp.cosh(u1)/mp.sqrt(2)
            expected=mp.exp((delta-offset)*(u3-u1))-1
            assert value*expected>0
            out.append(value)
            if n==1536:
                print(f"x={x} offset={float(delta):.7f} scaled G-={float(value):.10f} predicted={float(expected):.10f}")
    return out

left=test_grid(1024)
right=test_grid(1536)
error=max(abs(a-b) for a,b in zip(left,right))
print("maximum grid change",mp.nstr(error,6))
assert error<mp.mpf('1e-25')

# Pole profiles. Use a contour one scaled unit below the pole, with
# the dominant exponential removed. The earlier backward residue
# for j=3 is added in the same normalization.
from math import erf, sqrt, cosh, sin, pi, exp

for j,mu,sign in [(1,float(u1),1),(3,float(u3),-1)]:
    t=1000000.
    v=2*cosh(mu)
    D=sqrt(2)/(float(beta)*cosh(mu))
    z=(np.arange(-2400,2400)*.01-1j)/sqrt(t)
    k=1j*mu+z
    arg=float(beta)*np.sin(k)/2
    w=1/(np.cosh(arg)+1j*sign*np.sinh(arg))
    for prescribed in [-1.,0.,1.]:
        x=round(t*v+prescribed*sqrt(t))
        xi=(x-v*t)/sqrt(t)
        phase=1j*x*z-2j*t*(np.sin(k)-1j*j*float(a))
        val=(np.exp(phase)*w).sum().real*.01/(2*pi*sqrt(t)*D)
        if j==3:
            val+=(-1)**x*cosh(mu)/cosh(float(u1))*exp(x*(mu-float(u1))-8*float(a)*t)
        cdf=.5*(1+erf(xi/sqrt(4*j*float(a))))
        print(f"j={j} xi={xi:.6f} normalized={val:.8f} CDF={cdf:.8f}")
        assert abs(cdf-val)<.001
