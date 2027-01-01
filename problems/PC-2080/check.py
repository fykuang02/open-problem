"""Finite Schur, spectral averaging and atom tests in a 3D cube."""
from itertools import product
import numpy as np
rng = np.random.default_rng(9827)
L = 4
pts = list(product(range(L), repeat=3))
p = pts.pop(pts.index((L//2,)*3))
pts.insert(0,p)
H = np.diag(.2*rng.standard_normal(len(pts)))
for j,x in enumerate(pts):
    for i,y in enumerate(pts):
        if sum(min(abs(a-b),L-abs(a-b)) for a,b in zip(x,y))==1:
            H[i,j]=1
u = H[1:,0]
d,U = np.linalg.eigh(H[1:,1:])
v2 = (U.T@u)**2
count = 0
error = 0.
for value in (-100.,-2.,0.,.4,5.,100.):
    H[0,0]=value
    e,S = np.linalg.eigh(H)
    atoms=S[0,:]**2
    for E,eta in product(np.linspace(-5,5,21),(.15,.45)):
        z = E+1j*eta
        Q = z+sum(v2/(d-z))
        G = sum(atoms/(e-z))
        assert Q.imag>=eta
        error=max(error,abs(G-1/(value-Q)))
        assert abs(G-1/(value-Q))<1e-10
        assert abs(G)*Q.imag<=1+1e-10
        w=atoms[np.abs(e-E)<=eta]
        assert sum(w)<=2*eta*G.imag+1e-10
        assert sum(w**2)<=2*eta/Q.imag*sum(w)+1e-10
        # Average against a unit-mass sample density bounded by 1/8.
        arctan=np.arctan
        integral=arctan((4-Q.real)/Q.imag)-arctan((-4-Q.real)/Q.imag)
        assert 0<=integral/8<=np.pi/8
        count+=1
print("Finite checks:",count,"Schur error < 1e-10:",error<1e-10)
