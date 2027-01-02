"""Fourier elasticity and energy release, all quantities in box units."""
import numpy as np
rho=.25
def kappa(k):
    if k==0: return 1.
    z=np.pi*abs(k)
    return 2*(1-rho)*(z/np.tanh(z)-(z/np.sinh(z))**2) if z<280 else 2*(1-rho)*z
for k in [1,2,3,4,9]:
    n=np.arange(1,300001,dtype=float)
    series=8*(1-rho)*np.sum(k**2*n**2/(k**2+n**2)**2)
    error=kappa(k)-series
    assert 0<error<8*(1-rho)*k*k/len(n)
    print("mode, stiffness",k,kappa(k))
# Project the shear eigenstrain onto compatible symmetrized gradients.
def pressure(A,B):
    return 2*np.sum(A*B)+(1/rho-2)*np.trace(A)*np.trace(B)
S=np.array([[0.,.5],[.5,0.]])
for k in range(0,7):
    for n in range(-8,9):
        if k==n==0:continue
        F=[.5*(np.outer(a,[k,n])+np.outer([k,n],a)) for a in np.eye(2)]
        G=np.array([[pressure(a,b)for a in F]for b in F])
        L=np.array([pressure(a,S) for a in F])
        proj=pressure(S,S)-L@np.linalg.solve(G,L)
        assert abs(proj-4*(1-rho)*(k*n/(k*k+n*n))**2)<1e-13
# A smooth trial cut shorter than the full line wins for a diagonal wave.
N=8192
x=np.arange(N)/N
signal=np.sin(2*np.pi*x)
K=np.array([kappa(j)for j in np.fft.fftfreq(N,1/N)])
def gain(q):
    return np.mean(signal*q)**2/(np.abs(np.fft.fft(q)/N)**2@K)
full=gain(signal)
assert abs(full-.5/kappa(1))<1e-13
for gap in [1/32,1/64,1/128]:
    t=np.minimum(x,1-x)/gap
    cutoff=np.clip(2*t-1,0,1)
    cut=gain(cutoff*signal)
    print("gap, per-length improvement factor",gap,cut/(full*(1-gap)))
    assert cut>full*(1-gap)
# Independent constrained relaxation using two load channels
for M,D in [(1.,.1),(.6,3.),(10.,2.)]:
    # In energy-orthonormal coordinates, solve unit projection.
    A=np.array([np.sqrt(M),np.sqrt(D)])
    u=A/(A@A)
    frac=1-M*(u@u)
    assert abs(frac-D/(D+M))<1e-14
