"""Finite covariant trace and exponential-polynomial window tests."""
import numpy as np
from numpy.polynomial import Chebyshev, Polynomial

rng = np.random.default_rng(3832)
N = 31
x = np.arange(N,dtype=float)
H = np.diag(rng.uniform(-.5,.5,N))
H += np.diag(np.ones(N-1),1)+np.diag(np.ones(N-1),-1)
lam, Q = np.linalg.eigh(H)
def U(t):
    return (Q*np.exp(-1j*t*lam))@Q.T
def Y(t):
    return U(t).conj().T@(x[:,None]*U(t))-np.diag(x)

t, s = 1.3, 1.7
assert np.linalg.norm(Y(t+s)-Y(s)-U(s).conj().T@Y(t)@U(s))<1.e-10
dx = x[:,None]-x[None,:]
for r in (4.1,5,6):
    M = (abs(dx)**r*abs(U(t))**2).sum()/N
    for theta in (.02,.1,.5):
        error = U(t).conj().T@((dx-np.sin(theta*dx)/theta)*U(t))
        col = np.linalg.norm(U(s).conj().T@error@U(s),axis=0)
        assert abs((col**2).mean()-(abs(error)**2).sum()/N)<1e-11
        assert (col**2).mean() <= 4*theta**(r-2)*M
print("time increments, conjugated trace and three moment orders passed")

def jackson(t,m):
    return m*np.sinc(m*t/(2*np.pi))**4/np.sinc(t/(2*np.pi))**4
# A smooth test profile u+u^2. Its Laplace transform is explicit.
nodes, weights = np.polynomial.legendre.leggauss(160)
q = (nodes+1)/2
theta = np.arccos(2*q-1)
s = 1.25
phi = np.arccos(2*np.exp(-s)-1)
for m in [3,5,7]:
    coeff = np.convolve(m-abs(np.arange(-m+1,m)),m-abs(np.arange(-m+1,m)))/m**3
    a = 2*coeff[2*m-2:]*np.cos(np.arange(2*m-1)*phi)
    a[1:] *= 2
    poly = Chebyshev(a,domain=[0,1]).convert(kind=Polynomial)
    value = jackson(theta-phi,m)+jackson(theta+phi,m)
    assert abs(value-poly(q)).max()<1.e-6
    k = np.arange(1,len(poly.coef)+1)
    moment = 1/k**2+2/k**3
    # Independent Fourier integration by sampling after u = -log(q).
    u = 20*(nodes+1)
    angles = np.arccos(2*np.exp(-u)-1)
    K = jackson(angles-phi,m)+jackson(angles+phi,m)
    direct = 20*(weights@(K*np.exp(-u)*(u+u*u)))
    err = abs(poly.coef@moment-direct)
    assert err<1e-6
    print(f"degree={2*m-2}, transform reconstruction within 1e-6")
