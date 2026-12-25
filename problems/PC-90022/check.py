"""Finite-chain checks of the filtered witness and the inverse-cost bound."""
from itertools import product
import numpy as np

J = 1.
alpha = (np.sqrt(5.)-1.)/2
W = 4.
phi = .71
r = 4
L = 6

def model(b):
    sites = list(range(1-b,L+1))
    states = list(product([-1,1],repeat=len(sites)))
    idx = {v:i for i,v in enumerate(states)}
    H = np.zeros((len(states),len(states)))
    Z = np.zeros_like(H)
    for m,v in enumerate(states):
        for k,j in enumerate(sites):
            amp = J/2 if j<=0 else W
            H[m,m] += .5*v[k]*amp*np.cos(2*np.pi*alpha*j+phi)
            if j==r:
                Z[m,m] = v[k]
            if k:
                H[m,m] += J*.25*v[k-1]*v[k]
                if v[k-1]!=v[k]:
                    w = v[:k-1]+(v[k],v[k-1])+v[k+1:]
                    H[m,idx[w]] = J*.5
    return H,Z

def norm(A):
    return np.linalg.norm(A)/np.sqrt(len(A))

def deriv(H,X):
    return 1j*(H@X-X@H)

print("b     witness^2   r^2*derivative^2   inverse test norm")
for b in (0,1,2):
    H,Z = model(b)
    D,Q = np.linalg.eigh(H)
    X = Q.T@Z@Q
    om = D[:,None]-D[None,:]
    w = abs(X)**2/len(H)
    # Triangular time average for an explicit compactly supported test.
    f = np.sinc(.36*r*om/(2*np.pi))**2
    Y = Q@(X*f)@Q.T
    m = (w*f**2).sum()
    v = (w*(r*om*f)**2).sum()
    assert abs(norm(Y)**2-m)<1.e-11
    assert abs((r*norm(deriv(H,Y)))**2-v)<1.e-11
    for delta in (.10,.25,.5,1.,2.,4.):
        mask = abs(r*om)<=delta
        assert w[mask].sum() >= m-v/delta**2-1.e-11
        assert w[mask].sum()*np.min(f[mask])**2 <= m+1.e-11
    A = Q@(-1j*om*X/(om**2+.001))@Q.T
    assert norm(Z-deriv(H,A))*np.sqrt(m) >= m - np.sqrt(v)/r*norm(A)-1.e-11
    print("%d    %.8f   %.8f          %.8f"%(b,m,v,norm(A)))
    if b:
        H0,Z0 = model(0)
        M = deriv(H,np.kron(np.eye(2**b),1j*(H0@Z0-Z0@H0)))
        n = len(H0)
        tr = np.trace(M.reshape(2**b,n,2**b,n),axis1=0,axis2=2)/2**b
        assert np.allclose(tr,deriv(H0,1j*(H0@Z0-Z0@H0)))
print("Boundary partial trace and all spectral checks passed.")
