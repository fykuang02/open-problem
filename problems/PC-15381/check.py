"""Finite-volume checks for the ordered characteristic expansion."""
import os
for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"
import itertools
from functools import reduce

import numpy as np
from scipy.linalg import expm

I = np.eye(2)
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
L = 4
words = list(itertools.product(range(4), repeat=L))[1:]


def pauli(w):
    return reduce(np.kron, ([I, X, Y, Z][a] for a in w))


# Open kicked Ising chain. Construct the period in the physical Hilbert space.
kick = reduce(np.kron, [expm(-0.71j*X)]*L)
diag = sum(0.43*pauli([3 if i == j else 0 for i in range(L)])
           for j in range(L))
diag += sum(0.62*pauli([3 if i in (j, j+1) else 0 for i in range(L)])
            for j in range(L-1))
period = kick @ expm(-1j*diag)
basis = np.stack(list(map(pauli, words)))
new = period.conj().T @ basis @ period
U = np.einsum("aij,bij->ab", basis.conj(), new)/(2**L)
right = np.array([max(i for i, a in enumerate(w) if a) for w in words])
delta = right[:, None] - right[None, :]
eye = np.eye(len(right))
err = lambda x: np.max(np.abs(x))
assert err(U.conj().T @ U - eye) < 1e-12
assert err(U[abs(delta) > 1]) < 1e-12
source = words.index((1, 0, 0, 0))
psi = eye[:, source]
T = 7
powers = [np.linalg.matrix_power(U, j) for j in range(T+1)]
weight = np.array([abs(V @ psi)**2 for V in powers])
mean = weight @ right
var = weight @ (right**2) - mean**2
z = [V.conj().T @ ((right-mean[n])[:, None]*V) for n, V in enumerate(powers)]
a = np.diff(z, axis=0)
Apsi = a @ psi
theta = 0.31
print("Open kicked Ising chain, X at site 0")
print("n+1    mean      variance   increment   commutator_F   TV(A_n,X_1)")
for n in range(T):
    b = z[n+1] @ z[n+1] + z[n] @ z[n] - 2*z[n+1] @ z[n]
    comm = z[n] @ z[n+1] - z[n+1] @ z[n]
    assert err(b-a[n] @ a[n]-comm) < 1e-11
    d = b[source, source] + 2*(Apsi[n].conj() @ Apsi[:n].sum(axis=0))
    assert abs(var[n+1]-var[n]-d) < 1e-11
    V = powers[n]
    disp = delta - mean[n+1] + mean[n]
    for j, op in ((1, a[n]), (2, b)):
        assert err(V.conj().T @ U.conj().T @ (U*disp**j) @ V - op) < 1e-11
    E, E1 = (expm(1j*theta*M) for M in z[n:n+2])
    tilted = V.conj().T @ U.conj().T @ (U*np.exp(1j*theta*disp)) @ V
    assert err(E1-tilted @ E) < 1e-11
    remainder = tilted-eye-1j*theta*a[n]+0.5*theta**2*b
    bound = sum(abs(r-mean[n+1]+mean[n])**3 for r in (-1, 0, 1))*theta**3/6
    assert np.linalg.norm(remainder, 2) < bound + 1e-11
    assert abs(E1[source, source] - weight[n+1] @ np.exp(
        1j*theta*(right-mean[n+1]))) < 1e-11
    cov = (U @ Apsi[n]).conj()*(U @ psi) - a[n, source, source]*weight[1]
    tv = sum(abs(cov[right == x].sum()) for x in range(L)) if n else None
    extra = f"{tv:.6f}" if n else "-"
    print(f"{n+1:2}   {mean[n+1]:.6f}   {var[n+1]:.6f}   {d.real: .6f}     "
          f"{np.linalg.norm(comm):.6f}      {extra}")
print("Ordered variance, tilt and Taylor tests passed.")
