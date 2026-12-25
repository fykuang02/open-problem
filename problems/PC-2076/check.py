"""Check a genuinely twisted finite history using opposite conjugate half-circuits."""
import numpy as np
from scipy.linalg import expm

d = 5
L = 2*d
N = 2**d
rng = np.random.default_rng(41)
U = np.eye(N,dtype=complex)
for j in range(d-1):
    x = rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    u = np.linalg.qr(x)[0]
    U = np.kron(np.eye(2**(d-2-j)),np.kron(u,np.eye(2**j)))@U
# W = U tensor conj(U). Vectors are vectorized matrices, with action A -> U A U*.
assert np.linalg.norm(U@U.conj().T-np.eye(N)) < 1.e-12
assert np.linalg.norm(U-np.eye(N))>1
eig,V = np.linalg.eig(U)
assert np.linalg.norm(V.conj().T@V-np.eye(N))<1.e-11
# For clock t=1,2,3 no gate has acted in the other half.
f = np.zeros(L)
f[1:4] = [1.,2.,1.]
f /= np.linalg.norm(f)
I = np.eye(N)
Z = np.diag([1.,-1.])
B = np.stack([(V.conj().T@np.kron(np.eye(2**(d-1-j)),
              np.kron(Z,np.eye(2**j)))@V/np.sqrt(N)).flatten() for j in range(d)])
weights = (eig[:,None]*eig.conj()[None,:]).flatten()
# Choose Z in the conjugate half. I times Z transpose has the same matrix.
G = B.conj()@B.T
assert np.allclose(G,np.eye(d),rtol=0,atol=1.e-11)
energy = .5*L**2*np.linalg.norm(np.roll(f,1)-f)**2
tau = 0.02
E,C = np.zeros_like(G),np.zeros_like(G)
for b,w in zip(B.T,weights):
    shift = np.roll(np.eye(L,dtype=complex),1,axis=0)
    shift[0,-1] = w
    H = L**2*(np.eye(L)-.5*(shift+shift.conj().T))
    proj = np.outer(b.conj(),b)
    E += proj*(f@H@f)
    C += proj*(f@expm(-tau*H)@f)
assert np.max(abs(E-energy*G))<1.e-10
minheat = np.linalg.eigvalsh(C)[0]
assert minheat >= np.exp(-tau*energy)-1.e-10
print("clock length",L,"orthonormal probes",d)
print("compressed energy %.8f, minimum heat %.8f, Jensen floor %.8f" %
      (energy,minheat,np.exp(-tau*energy)))
