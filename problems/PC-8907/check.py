"""Noncommuting gauge cosets and a product dual-frame check."""
import numpy as np
from scipy.linalg import expm
from itertools import product
from functools import reduce

I = np.eye(2,dtype=complex)
X = np.array([[0,1],[1,0]],complex)
Z = np.diag([1.,-1.]).astype(complex)
Y = 1j*X@Z

def kron(*a):
    return reduce(np.kron,a)

G1,G2 = kron(X,X,I),kron(I,Z,Z)
G = [np.eye(8),G1,G2,G1@G2]
H = .74*G1-.56*G2
assert np.linalg.norm(G1@G2+G2@G1)<1e-12

def project_error(a):
    return np.linalg.norm(a-sum(np.trace(g.conj().T@a)*g/8 for g in G))

for P in [kron(X,I,I),kron(I,Y,I),kron(I,I,X)]:
    sample = []
    for t in [-2.1,.3,.5,1.7]:
        U = expm(1j*t*H)
        Pt = U@P@U.conj().T
        assert project_error(P@Pt)<1e-12
        sample.append(Pt)
    assert all(project_error(a@b)<1e-12 for a in sample for b in sample)
print('single-reservoir cosets and two-time gauge products passed')

# A tetrahedral density basis and dual on each qubit.
ns = np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3.)
bloch = [x*X+y*Y+z*Z for x,y,z in ns]
states = [(I+A)/2 for A in bloch]
dual = [(I+3*A)/4 for A in bloch]
assert np.allclose([[np.trace(a@b) for b in states] for a in dual],np.eye(4))
d = 8
I8 = np.eye(d)
# Explicit auxiliary example with independent depolarization plus a weak Hamiltonian.
L = -.001j*(np.kron(I8,H)-np.kron(H.T,I8))
for i,P in product(range(3),[X,Y,Z]):
    A = kron(*[P if i==j else I for j in range(3)])
    L += (np.kron(A.conj(),A)-np.eye(64))/4
S = expm(4*L)
Choi = S.reshape(d,d,d,d,order='F').transpose(0,2,1,3).reshape(64,64)/d
assert np.allclose(Choi,Choi.conj().T)
D = np.array([kron(*t) for t in product(dual,repeat=3)])
F = np.array([kron(*t) for t in product(states,repeat=3)])
w = np.einsum('iab,jcd,bdac->ij',D,D,Choi.reshape(d,d,d,d),optimize=True)
assert w.real.min()>0 and abs(w.sum()-1)<1e-10
restored = np.einsum('ij,iab,jcd->acbd',w,F,F,optimize=True).reshape(64,64)
assert np.allclose(Choi,restored)
print('positive Choi decomposition with',w.size,'coordinates passed')
