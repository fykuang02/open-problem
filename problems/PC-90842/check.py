"""Exact matrix checks of the spectral transport argument."""
import numpy as np

N, U, beta = 3, 0.23, 7.0
D = 1 << (2 * N)
eye = np.eye(D)
c = np.zeros((2 * N, D, D), complex)
for j in range(2 * N):
    for v in range(D):
        if v & (1 << j):
            c[j, v ^ (1 << j), v] = (-1)**((v % (1 << j)).bit_count())
h = np.array([[0, 0.8-0.3j, 0.2+0.7j],
              [0.8+0.3j, 0, -0.65+0.2j],
              [0.2-0.7j, -0.65-0.2j, 0]])
n = c.conj().transpose(0, 2, 1) @ c
H0 = sum(h[i, j] * c[s+i].conj().T @ c[s+j]
         for i in range(N) for j in range(N) for s in (0, N))
V = sum((n[i] - eye/2) @ (n[i+N] - eye/2) for i in range(N))
E, psi = np.linalg.eigh(H0 + U*V)
energy, vec = np.linalg.eigh(h)
omega = E[None, :] - E[:, None]
p = np.exp(-beta*(E-E.min()))
p /= p.sum()
w = p[None, :] + p[:, None]


def rotate(x):
    return psi.conj().T @ x @ psi


def thermal(x, filt=True):
    return np.sqrt((abs(rotate(x))**2 * p[None, :] * filt).sum())


modes = np.einsum('ia,sijk->sajk', vec.conj(), c.reshape(2, N, D, D))
for s in (0, 1):
    res = (n[(1-s)*N:(2-s)*N] - eye/2) @ c[s*N:(s+1)*N]
    R = np.einsum('ia,ijk->ajk', vec.conj(), res)
    x, y = rotate(modes[s]), rotate(R)
    assert np.max(abs((omega-energy[:, None, None])*x-U*y)) < 2e-13
    assert np.allclose((w*abs(x)**2).sum((1, 2)), 1, atol=1e-12, rtol=0)
    assert np.allclose((w*abs(y)**2).sum((1, 2)), .25, atol=1e-12, rtol=0)
    assert np.max(abs((abs(rotate(res))**2-abs(y)**2).sum(0))) < 1e-13
    for a, z in enumerate(energy):
        field = modes[s, a] if z > 0 else modes[s, a].conj().T
        assert thermal(field) <= U/abs(z) + np.exp(-beta*abs(z)/4)
print("Both spins: frequency identity, residual weights, basis sum and thermal bound passed")
print("free eigenvalues", *(f"{z:.6f}" for z in energy))
A, B, C = modes[1, -1].conj().T, modes[1, 0], modes[0, 0]
Y = A @ B @ C
delta = energy[-1]-2*energy[0]
assert np.max(abs(Y @ H0 - H0 @ Y + delta*Y)) < 1e-13
for b in (.17, .45, .9):
    value = thermal(Y, abs(omega)<b)
    rhs = U*thermal(Y @ V - V @ Y)/(delta-b)
    assert value <= rhs + 1e-13
    print(f"window {b:.2f} negative triple {value:.8f} projected bound {rhs:.8f}")
# A filled creator must exchange through the corresponding annihilator.
F = modes[1, 0]
assert np.max(abs((F.conj().T @ F - eye) @ C - F @ C @ F.conj().T)) < 1e-13
print("Filled-mode contraction and exchange sign passed")
